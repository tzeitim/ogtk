"""Per-(cell, intBC) chimera detection for PEtracer libraries.

Production implementation of the Phase A scoring algorithm. Full discussion in
`analyses/bayes_chimera/summary.md`; the present module is the streamlined,
production-ready version of that exploratory work.

## Concept

The PEtracer cassette is a tandem-repeat structure prone to PCR template
switching at triplet hotspots, AND in-cell single-strand-annealing repair
across the same triplets (notably in fast-recording 4T1 lines). Both
mechanisms produce reads that "skip" segments of the cassette, with identical
length distributions — so length cannot discriminate. The discriminating
signal is **sequence content with intBC-level reproducibility**:

  * **Bulk libraries** define what real molecules look like via a
    *per-intBC validated reference*: each `(intbc, transition, consensus_seq)`
    triple is kept iff supported by ≥N UMIs of the same intBC in the same
    bulk. Reproducibility within an intBC distinguishes real biological
    deletions (consistent across UMIs of one cell) from stochastic chimeras.
  * **Single-cell libraries** are scored per-(cell, intBC) by
      - aggregating UMI consensuses into a chain (one of four strategies),
      - computing `canonical_fraction` (structural, on canonical-consecutive
        transitions vs path-skip), and
      - computing `validated_match_fraction` (vmf, sequence-level matching to
        the validated reference).

Validated on the s3_3c SC library against an independent gold-standard cell-
line consistency truth (intBCs are unique per cell line, so a cell carrying an
intBC from another line is direct contamination). AUROC = 0.83 under the
recommended `graph_max_weight` chain strategy; vmf ≥ 0.3 is the F1-optimal
threshold (95% allele retention, 96% cell retention vs no filtering).

## Public API

  * `canonical_metas(cassette_type)` — META labels for a cassette type,
    including `_CASSETTE_START_` and `_CASSETTE_END_` anchors.
  * `canonical_path_transitions(cassette_type)` — consecutive transitions
    along the canonical path.
  * `filter_to_canonical(assembled_ldf, cassette_type)` — drop rows with
    METAs outside the cassette's range (filters phantom fuzzy-match hits).
  * `build_per_intbc_reference(parsed_reads_ldf, assembled_ldf, cassette_type, min_umis=3)` —
    bulk-side: produce the validated reference table.
  * `aggregate_chain_per_cell_intbc(parsed_reads_ldf, assembled_ldf,
        cassette_type, strategy, bulk_reference=None)` — SC-side: emit one row
    per (cell, intBC, transition) with a strategy-chosen consensus chain.
  * `score_per_pair(consensus_df, reference_df, cassette_type)` — emit
    `canonical_fraction` and `validated_match_fraction` per (cell, intBC).
  * `annotate_alleles(scores_df, alleles_df, vmf_threshold=None)` — join scores
    onto an `alleles_pl`-shape DataFrame; optionally drop rows below threshold.
  * `CHAIN_STRATEGIES` — tuple of available chain-selection strategy names.
"""

from __future__ import annotations

from collections import defaultdict
from typing import Optional

import numpy as np
import polars as pl


# ---------------------------------------------------------------------------
# Cassette geometry
# ---------------------------------------------------------------------------


CASSETTE_START = "_CASSETTE_START_"
CASSETTE_END = "_CASSETTE_END_"


def canonical_metas(cassette_type: str) -> list[str]:
    """The biological META set for a cassette type, including end anchors."""
    if cassette_type == "5mer":
        n = 4
    elif cassette_type == "10mer":
        n = 9
    elif cassette_type == "20mer":
        n = 19
    else:
        raise ValueError(f"unknown cassette_type {cassette_type!r}")
    return [CASSETTE_START] + [f"META{i:02d}" for i in range(1, n + 1)] + [CASSETTE_END]


def canonical_path_transitions(cassette_type: str) -> list[tuple[str, str]]:
    """Consecutive transitions along the canonical META path."""
    metas = canonical_metas(cassette_type)
    return list(zip(metas[:-1], metas[1:]))


def filter_to_canonical(
    assembled_ldf: pl.LazyFrame, cassette_type: str
) -> pl.LazyFrame:
    """Drop rows whose transition involves a META outside the cassette's range.

    Keeps transitions where BOTH endpoints are in `canonical_metas(cassette_type)` —
    includes consecutive-canonical AND path-skip transitions within the
    cassette's set (path-skips can be real biology). Phantom hits to METAs
    outside the cassette (from fuzzy matching against the union metas table)
    are removed.
    """
    canon = canonical_metas(cassette_type)
    return assembled_ldf.filter(
        pl.col("start_meta").is_in(canon) & pl.col("end_meta").is_in(canon)
    )


# ---------------------------------------------------------------------------
# Bulk: build the per-intBC validated reference
# ---------------------------------------------------------------------------


def build_per_intbc_reference(
    parsed_reads_ldf: pl.LazyFrame,
    assembled_ldf: pl.LazyFrame,
    cassette_type: str,
    min_umis: int = 3,
    intbc_col: str = "intbc_assigned",
    source_label: str | None = None,
) -> pl.DataFrame:
    """Build the per-intBC validated reference for one bulk library.

    For each `(intbc, start_meta, end_meta, consensus_seq)` quadruple, count
    distinct UMIs supporting it in the bulk; keep entries supported by ≥
    `min_umis` UMIs of the same intBC. Includes both canonical-consecutive
    and reproducible path-skip transitions.

    Output schema:
        intbc, start_meta, end_meta, consensus_seq, n_umis_max, n_umis_total,
        validating_libraries (list[str])

    `n_umis_max` and `n_umis_total` will be equal for a single-bulk reference.
    Combine multiple bulk references by concatenating them and grouping by
    `(intbc, start_meta, end_meta, consensus_seq)` taking max/sum/union.
    """
    umi_lookup = (
        parsed_reads_ldf
        .filter(pl.col(intbc_col).is_not_null())
        .select(["sbc", "umi", pl.col(intbc_col).alias("intbc")])
        .unique(subset=["sbc", "umi"], keep="first")
    )
    asm = filter_to_canonical(assembled_ldf, cassette_type).select(
        ["sbc", "umi", "start_meta", "end_meta", "consensus_seq"]
    )
    enriched = asm.join(umi_lookup, on=["sbc", "umi"], how="inner")

    counts = (
        enriched
        .group_by(["intbc", "start_meta", "end_meta", "consensus_seq"])
        .agg(pl.col("umi").n_unique().alias("n_umis"))
        .collect()
    )
    validated = counts.filter(pl.col("n_umis") >= min_umis)
    label = source_label or "bulk"
    return validated.with_columns(
        pl.col("n_umis").alias("n_umis_max"),
        pl.col("n_umis").alias("n_umis_total"),
        pl.lit([label]).alias("validating_libraries"),
    ).drop("n_umis")


def merge_per_intbc_references(
    refs: list[pl.DataFrame],
) -> pl.DataFrame:
    """Combine per-bulk references into one (max UMI count, union of sources)."""
    combined = pl.concat(refs, how="vertical_relaxed")
    return (
        combined
        .group_by(["intbc", "start_meta", "end_meta", "consensus_seq"])
        .agg(
            pl.col("n_umis_max").max().alias("n_umis_max"),
            pl.col("n_umis_total").sum().alias("n_umis_total"),
            pl.col("validating_libraries").list.explode().unique().alias("validating_libraries"),
        )
    )


# ---------------------------------------------------------------------------
# Single-cell: chain-selection strategies
# ---------------------------------------------------------------------------


CHAIN_STRATEGIES = (
    "per_transition_mode",   # baseline: independent transition modes (may yield Frankenstein chains)
    "modal_chain",           # most-frequent observed UMI chain
    "graph_max_weight",      # max-weighted path through the META-state DAG (recommended default)
    "viterbi_with_prior",    # graph_max_weight + bulk-prior regularisation
)
DEFAULT_STRATEGY = "graph_max_weight"


def _per_umi_canonical_consensuses(
    parsed_reads_ldf: pl.LazyFrame,
    assembled_ldf: pl.LazyFrame,
    cassette_type: str,
    intbc_col: str = "intbc_assigned",
) -> pl.DataFrame:
    """Per-UMI canonical-only consensus rows enriched with cbc + intbc."""
    canon = canonical_metas(cassette_type)
    umi_lookup = (
        parsed_reads_ldf
        .filter(pl.col(intbc_col).is_not_null())
        .select(["sbc", "umi", "cbc", pl.col(intbc_col).alias("intbc")])
        .unique(subset=["sbc", "umi"], keep="first")
    )
    return (
        assembled_ldf
        .filter(pl.col("start_meta").is_in(canon) & pl.col("end_meta").is_in(canon))
        .join(umi_lookup, on=["sbc", "umi"], how="inner")
        .select(["cbc", "intbc", "umi", "start_meta", "end_meta", "consensus_seq", "_n_segments"])
        .collect()
    )


def _strategy_per_transition_mode(per_umi: pl.DataFrame) -> pl.DataFrame:
    counts = (
        per_umi.lazy()
        .group_by(["cbc", "intbc", "start_meta", "end_meta", "consensus_seq"])
        .agg(pl.col("_n_segments").sum().alias("n"))
    )
    return (
        counts
        .group_by(["cbc", "intbc", "start_meta", "end_meta"])
        .agg(
            pl.col("n").sum().alias("n_reads"),
            pl.col("consensus_seq").sort_by("n", descending=True).first().alias("consensus_seq"),
            pl.len().alias("n_distinct_segs"),
        )
        .collect()
    )


def _strategy_modal_chain(per_umi: pl.DataFrame) -> pl.DataFrame:
    keys = (
        per_umi.lazy()
        .with_columns(
            (pl.col("start_meta") + ">" + pl.col("end_meta") + ":" + pl.col("consensus_seq"))
            .alias("link")
        )
        .group_by(["cbc", "intbc", "umi"])
        .agg(
            pl.col("link").sort().str.join("||").alias("chain_key"),
            pl.col("_n_segments").sum().alias("umi_total_reads"),
        )
        .collect()
    )
    chain_stats = (
        keys.lazy()
        .group_by(["cbc", "intbc", "chain_key"])
        .agg(pl.len().alias("n_umis"), pl.col("umi_total_reads").sum().alias("chain_reads"))
        .sort(["cbc", "intbc", "n_umis", "chain_reads"], descending=[False, False, True, True])
        .group_by(["cbc", "intbc"], maintain_order=True)
        .first()
        .select(["cbc", "intbc", pl.col("chain_key").alias("modal_chain_key")])
        .collect()
    )
    modal_umis = keys.join(
        chain_stats, on=["cbc", "intbc"], how="inner"
    ).filter(pl.col("chain_key") == pl.col("modal_chain_key"))
    contributing = per_umi.join(
        modal_umis.select(["cbc", "intbc", "umi"]),
        on=["cbc", "intbc", "umi"], how="inner",
    )
    return _strategy_per_transition_mode(contributing)


def _strategy_graph_path(
    per_umi: pl.DataFrame,
    cassette_type: str,
    bulk_priors: Optional[pl.DataFrame] = None,
    use_prior: bool = False,
) -> pl.DataFrame:
    canon_states = canonical_metas(cassette_type)
    state_idx = {s: i for i, s in enumerate(canon_states)}
    N = len(canon_states)

    log_prior: dict[tuple[str, str, str, str], float] = {}
    if use_prior and bulk_priors is not None:
        for row in bulk_priors.iter_rows(named=True):
            key = (row["intbc"], row["start_meta"], row["end_meta"], row["consensus_seq"])
            log_prior[key] = float(np.log(max(row["n_umis_max"], 1)))
    EPS_PRIOR = 0.0

    out_rows = []
    grouped = per_umi.group_by(["cbc", "intbc"])
    for (cbc, intbc), grp in grouped:
        edges: dict[tuple[int, int], dict[str, set]] = defaultdict(lambda: defaultdict(set))
        edge_umi_reads: dict[tuple[int, int, str, str], int] = {}
        for r in grp.iter_rows(named=True):
            sm, em, c, u = r["start_meta"], r["end_meta"], r["consensus_seq"], r["umi"]
            if sm not in state_idx or em not in state_idx:
                continue
            si, ei = state_idx[sm], state_idx[em]
            if ei <= si:
                continue
            edges[(si, ei)][c].add(u)
            k = (si, ei, c, u)
            edge_umi_reads[k] = edge_umi_reads.get(k, 0) + r["_n_segments"]

        if not edges:
            continue

        best_score = [0.0] * N
        backptr: list[tuple[int, str] | None] = [None] * N
        for s in range(N):
            for (ss, ee), conses in edges.items():
                if ss != s:
                    continue
                for c, umis in conses.items():
                    edge_weight = float(np.log(len(umis) + 1))
                    if use_prior:
                        edge_weight += log_prior.get(
                            (intbc, canon_states[ss], canon_states[ee], c), EPS_PRIOR
                        )
                    cand = best_score[s] + edge_weight
                    if cand > best_score[ee]:
                        best_score[ee] = cand
                        backptr[ee] = (s, c)

        target = max(range(N), key=lambda i: best_score[i])
        path_edges = []
        cur = target
        while True:
            bp = backptr[cur]
            if bp is None:
                break
            prev, c = bp
            path_edges.append((prev, cur, c))
            cur = prev
        path_edges.reverse()
        if not path_edges:
            continue

        for s, e, c in path_edges:
            umis_on_edge = edges[(s, e)][c]
            n_reads = sum(edge_umi_reads.get((s, e, c, u), 0) for u in umis_on_edge)
            out_rows.append({
                "cbc": cbc, "intbc": intbc,
                "start_meta": canon_states[s], "end_meta": canon_states[e],
                "consensus_seq": c,
                "n_reads": int(n_reads) if n_reads > 0 else 1,
                "n_distinct_segs": len(edges[(s, e)]),
            })

    if not out_rows:
        return pl.DataFrame(schema={
            "cbc": pl.String, "intbc": pl.String,
            "start_meta": pl.String, "end_meta": pl.String,
            "consensus_seq": pl.String, "n_reads": pl.Int64, "n_distinct_segs": pl.UInt32,
        })
    return pl.DataFrame(out_rows)


# ---------------------------------------------------------------------------
# Per-UMI intBC assignment (replaces the count-vote in preprocess)
# ---------------------------------------------------------------------------


def assign_intbc_per_umi(
    parsed_reads_ldf: pl.LazyFrame,
    assembled_ldf: pl.LazyFrame,
    bulk_reference_df: pl.DataFrame,
    cassette_type: str,
    intbc_col: str = "intbc_assigned",
) -> pl.DataFrame:
    """Assign one intBC per UMI by sequence-content match to the bulk reference.

    Algorithm (replaces the upstream per-read count-vote):
      1. Invert the bulk per-intBC reference into
         `(transition, consensus_seq) -> {intbcs that have this exact entry}`.
      2. For each UMI's per-(transition) assembled consensus, look up the
         inverted table to find which bulk-known intBCs claim its consensus.
      3. Tally votes across canonical transitions per candidate intBC. Pick the
         intBC with the most votes. Tie-break in favour of the count-vote
         `intbc_assigned` if it tied, else lexicographically.
      4. UMIs whose top vote is 0 (no transitions matched any reference entry)
         get `intbc_refined = None` (unassignable; should be dropped).

    `intbc_col` names the column in `parsed_reads_ldf` carrying a candidate
    intBC per UMI (typically the legacy count-vote field, used only as a
    tiebreaker — pass any column that contains a per-UMI intBC label, or
    None-equivalent).

    Output schema:
        cbc, umi, intbc_assigned, intbc_refined,
        n_transitions_observed, n_transitions_supporting_refined, refine_score
    """
    from collections import Counter, defaultdict

    canon = canonical_metas(cassette_type)
    umi_lookup = (
        parsed_reads_ldf
        .select(["sbc", "umi", "cbc", pl.col(intbc_col).alias("intbc_assigned")])
        .unique(subset=["sbc", "umi"], keep="first")
    )
    per_umi = (
        assembled_ldf
        .filter(pl.col("start_meta").is_in(canon) & pl.col("end_meta").is_in(canon))
        .join(umi_lookup, on=["sbc", "umi"], how="inner")
        .select(["cbc", "umi", "intbc_assigned", "start_meta", "end_meta", "consensus_seq", "_n_segments"])
        .collect()
    )

    inv: dict[tuple[str, str, str], set[str]] = defaultdict(set)
    for row in bulk_reference_df.iter_rows(named=True):
        key = (row["start_meta"], row["end_meta"], row["consensus_seq"])
        inv[key].add(row["intbc"])

    out_rows = []
    for (cbc, umi), grp in per_umi.group_by(["cbc", "umi"]):
        intbc_assigned = grp["intbc_assigned"][0]
        votes: Counter = Counter()
        n_transitions = 0
        for r in grp.iter_rows(named=True):
            n_transitions += 1
            for b in inv.get((r["start_meta"], r["end_meta"], r["consensus_seq"]), ()):
                votes[b] += 1

        if not votes:
            refined = None
            top_vote = 0
        else:
            top_vote = max(votes.values())
            top_intbcs = [b for b, v in votes.items() if v == top_vote]
            refined = (
                intbc_assigned if intbc_assigned in top_intbcs else sorted(top_intbcs)[0]
            )

        out_rows.append({
            "cbc": cbc,
            "umi": umi,
            "intbc_assigned": intbc_assigned,
            "intbc_refined": refined,
            "n_transitions_observed": n_transitions,
            "n_transitions_supporting_refined": top_vote,
            "refine_score": (top_vote / n_transitions) if n_transitions > 0 else 0.0,
        })

    return pl.DataFrame(out_rows)


def aggregate_chain_per_cell_intbc(
    parsed_reads_ldf: pl.LazyFrame,
    assembled_ldf: pl.LazyFrame,
    cassette_type: str,
    strategy: str = DEFAULT_STRATEGY,
    bulk_reference: Optional[pl.DataFrame] = None,
    intbc_col: str = "intbc_assigned",
) -> pl.DataFrame:
    """Per-(cell, intBC) consensus chain via the chosen strategy.

    All strategies emit one row per (cbc, intbc, start_meta, end_meta) with
    `consensus_seq`, `n_reads`, `n_distinct_segs`. See `CHAIN_STRATEGIES` for
    the available options; `viterbi_with_prior` requires `bulk_reference`.
    """
    if strategy not in CHAIN_STRATEGIES:
        raise ValueError(f"unknown strategy {strategy!r}; pick one of {CHAIN_STRATEGIES}")
    per_umi = _per_umi_canonical_consensuses(parsed_reads_ldf, assembled_ldf, cassette_type, intbc_col)
    if strategy == "per_transition_mode":
        return _strategy_per_transition_mode(per_umi)
    if strategy == "modal_chain":
        return _strategy_modal_chain(per_umi)
    if strategy == "graph_max_weight":
        return _strategy_graph_path(per_umi, cassette_type, bulk_priors=None, use_prior=False)
    if strategy == "viterbi_with_prior":
        if bulk_reference is None:
            raise ValueError("viterbi_with_prior requires bulk_reference")
        return _strategy_graph_path(per_umi, cassette_type, bulk_priors=bulk_reference, use_prior=True)
    raise AssertionError("unreachable")


# ---------------------------------------------------------------------------
# Scoring
# ---------------------------------------------------------------------------


def score_per_pair(
    consensus_df: pl.DataFrame,
    reference_df: pl.DataFrame,
    cassette_type: str,
) -> pl.DataFrame:
    """Score each (cell, intBC) pair against the per-intBC validated reference.

    Output columns:
        cbc, intbc, total_reads, canonical_reads, validated_reads,
        n_transitions_covered, canonical_fraction, validated_match_fraction
    """
    canon_consec = set(canonical_path_transitions(cassette_type))
    marked = consensus_df.with_columns(
        pl.struct(["start_meta", "end_meta"]).map_elements(
            lambda s: (s["start_meta"], s["end_meta"]) in canon_consec,
            return_dtype=pl.Boolean,
        ).alias("is_canonical_consec"),
    )
    val = reference_df.select(
        ["intbc", "start_meta", "end_meta", "consensus_seq",
         pl.lit(True).alias("_validated_match_per_intbc")]
    )
    marked = marked.join(
        val, on=["intbc", "start_meta", "end_meta", "consensus_seq"], how="left"
    ).with_columns(pl.col("_validated_match_per_intbc").fill_null(False))

    return (
        marked.group_by(["cbc", "intbc"])
        .agg(
            pl.col("n_reads").sum().alias("total_reads"),
            pl.col("n_reads").filter(pl.col("is_canonical_consec")).sum().alias("canonical_reads"),
            pl.col("n_reads").filter(pl.col("_validated_match_per_intbc")).sum().alias("validated_reads"),
            pl.len().alias("n_transitions_covered"),
        )
        .with_columns(
            (pl.col("canonical_reads") / pl.col("total_reads")).alias("canonical_fraction"),
            (pl.col("validated_reads") / pl.col("total_reads")).alias("validated_match_fraction"),
        )
    )


def annotate_alleles(
    scores_df: pl.DataFrame,
    alleles_df: pl.DataFrame,
    vmf_threshold: Optional[float] = None,
    cellbc_col: str = "cellBC",
    intbc_col: str = "intBC",
) -> pl.DataFrame:
    """Join per-(cell, intBC) scores onto an `alleles_pl`-shape DataFrame.

    `cellbc_col` and `intbc_col` are the column names in `alleles_df` (default
    `cellBC` / `intBC` matching the existing alleles_pl schema).

    If `vmf_threshold` is set, drop rows with `validated_match_fraction <
    vmf_threshold`.

    The annotated frame carries: validated_match_fraction, canonical_fraction,
    pair_total_reads (= n reads of the (cell, intBC) pair).
    """
    score_cols = scores_df.select([
        pl.col("cbc").alias(cellbc_col),
        pl.col("intbc").alias(intbc_col),
        pl.col("total_reads").alias("pair_total_reads"),
        "canonical_fraction",
        "validated_match_fraction",
    ])
    annotated = (
        alleles_df.join(score_cols, on=[cellbc_col, intbc_col], how="left")
        .with_columns(
            pl.col("validated_match_fraction").fill_null(0.0),
            pl.col("canonical_fraction").fill_null(0.0),
            pl.col("pair_total_reads").fill_null(0),
        )
    )
    if vmf_threshold is not None:
        annotated = annotated.filter(pl.col("validated_match_fraction") >= vmf_threshold)
    return annotated
