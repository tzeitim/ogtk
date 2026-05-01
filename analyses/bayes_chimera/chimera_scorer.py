"""Per-UMI chimera scoring for PEtracer libraries.

Operates on the existing `intermediate/assembled_debug.parquet` produced by
the fracture pipeline — one row per (sbc, umi, start_meta, end_meta) with the
de-Bruijn-assembled `consensus_seq` for each UMI's segment at that transition.
Sequencing noise has already been resolved upstream by the assembly step.

Scoring is **per UMI**, signal B only (UCHIME-style on the UMI's consensus
allele pattern across canonical transitions). The within-UMI heterogeneity
signal we considered earlier collapses post-assembly — by construction every
(umi, transition) row carries a single agreed consensus.

- **Stage 1**: per-position independent-frequency `S_indep`. Cheap; routes
  obvious-clean (top tail) and obvious-rare-but-coherent (bottom tail) UMIs
  past Stage 2.
- **Stage 2 (UCHIME)**: best two-parent split vs best single-parent across
  the canonical META path. Only applies to UMIs that cover the full path.
- Final per-UMI `p_chimera` is consumed by the intBC posterior as a UMI-level
  reject filter.

The metas table used during fracture is the union across cassette types
(5mer / 10mer / 20mer share names), so segmentation can produce phantom
transitions outside the cassette's biological range. We filter to the
canonical META set at ingest. See `outlook.md` for the META19 phantom-hit
note.
"""

from __future__ import annotations

import polars as pl


# ---------------------------------------------------------------------------
# Canonical paths (per cassette type)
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

    Keeps transitions where BOTH endpoints are in `canonical_metas(cassette_type)`.
    This includes consecutive-path transitions AND path-skipping transitions
    within the canonical range (real deletions or chimeras at canonical METAs);
    only phantom transitions involving METAs outside the cassette are removed.
    """
    canon = canonical_metas(cassette_type)
    return assembled_ldf.filter(
        pl.col("start_meta").is_in(canon) & pl.col("end_meta").is_in(canon)
    )


def filter_well_covered_umis(
    assembled_ldf: pl.LazyFrame,
    min_n_segments: int = 3,
) -> pl.LazyFrame:
    """Keep only UMIs whose every transition has `_n_segments >= min_n_segments`.

    `_n_segments` is the number of reads contributing segments to that
    (umi, transition)'s consensus. Multi-read coverage is what makes the
    upstream de Bruijn assembly's error correction effective; with `>=3`
    reads, singleton sequencing errors are reliably filtered out and any
    surviving disagreement is real chimera evidence (not noise).

    Empirically `_n_segments` is uniform within a UMI (a long read either
    covers a transition or it doesn't), so `min(_n_segments) per UMI ==
    max(_n_segments) per UMI` for nearly all UMIs.
    """
    well_covered_keys = (
        assembled_ldf
        .group_by(["sbc", "umi"])
        .agg(pl.col("_n_segments").min().alias("_min_nseg"))
        .filter(pl.col("_min_nseg") >= min_n_segments)
        .select(["sbc", "umi"])
    )
    return assembled_ldf.join(well_covered_keys, on=["sbc", "umi"], how="inner")


def compute_canonical_fraction(
    assembled_ldf: pl.LazyFrame,
    cassette_type: str,
    weight_col: str = "_n_segments",
    group_cols: tuple[str, ...] = ("sbc", "umi"),
) -> pl.LazyFrame:
    """Per-group fraction of reads on consecutive-canonical transitions.

    Counts reads (`weight_col`) on the cassette's consecutive canonical
    transitions vs reads on path-skip transitions within the canonical META
    set. The denominator is restricted to canonical-META transitions (rows
    where both endpoints are in the cassette's META set), so phantom
    cross-cassette transitions are excluded.

    Output columns: `*group_cols`, total_reads, canonical_reads,
    canonical_fraction.

    A `canonical_fraction == 1.0` means all of the group's reads sit on the
    consecutive path (likely real molecule). `canonical_fraction == 0.0`
    means none of the reads sit on consecutive transitions — the group is
    dominated by path-skip patterns characteristic of PCR template-switching.
    """
    canon = canonical_metas(cassette_type)
    canon_consec = set(canonical_path_transitions(cassette_type))

    in_canon = (
        pl.col("start_meta").is_in(canon) & pl.col("end_meta").is_in(canon)
    )
    is_consec = pl.struct(["start_meta", "end_meta"]).map_elements(
        lambda s: (s["start_meta"], s["end_meta"]) in canon_consec,
        return_dtype=pl.Boolean,
    )

    base = assembled_ldf.filter(in_canon).with_columns(
        is_consec.alias("_is_canonical_consec")
    )

    return (
        base.group_by(list(group_cols))
        .agg(
            pl.col(weight_col).sum().alias("total_reads"),
            pl.col(weight_col).filter(pl.col("_is_canonical_consec")).sum().alias("canonical_reads"),
        )
        .with_columns(
            (pl.col("canonical_reads") / pl.col("total_reads")).alias("canonical_fraction")
        )
    )


def aggregate_segments_by_cell_intbc(
    parsed_reads_ldf: pl.LazyFrame,
    segments_ldf: pl.LazyFrame,
    cassette_type: str,
    intbc_col: str = "intbc_assigned",
) -> pl.LazyFrame:
    """Aggregate segments at the (cell, intBC) level and emit per-transition consensus.

    Single-cell libraries have low reads-per-UMI but many UMIs per
    (cell, intBC). Pooling segments at the (cbc, intbc) level recovers the
    multi-read coverage needed for clean assembly and chimera detection.

    Procedure:
      1. Build a per-UMI lookup `(sbc, umi) -> (cbc, intbc)` from `parsed_reads`,
         using `intbc_assigned` (the existing count-vote per-UMI intBC).
      2. Join into the segments table — each segment row picks up its
         contributing read's `(cbc, intbc)`.
      3. Restrict to canonical transitions for the cassette type.
      4. Group by `(cbc, intbc, start_meta, end_meta, segment_seq)` and count
         contributing reads. The most-frequent segment per
         `(cbc, intbc, transition)` is the consensus.

    Output columns:
        cbc, intbc, start_meta, end_meta, consensus_seq, n_reads,
        n_distinct_segs
    where `n_reads` is the total number of reads contributing at that
    (cbc, intbc, transition) and `n_distinct_segs` is the number of distinct
    segment_seq variants observed (informative for within-(cell, intbc)
    heterogeneity).
    """
    canon = canonical_metas(cassette_type)

    umi_lookup = (
        parsed_reads_ldf
        .filter(pl.col(intbc_col).is_not_null())
        .select(["sbc", "umi", "cbc", pl.col(intbc_col).alias("intbc")])
        .unique(subset=["sbc", "umi"], keep="first")
    )

    seg_canon = segments_ldf.filter(
        pl.col("start_meta").is_in(canon) & pl.col("end_meta").is_in(canon)
    )

    enriched = seg_canon.join(umi_lookup, on=["sbc", "umi"], how="inner")

    counts = (
        enriched
        .group_by(["cbc", "intbc", "start_meta", "end_meta", "segment_seq"])
        .agg(pl.len().alias("n"))
    )

    # Per (cbc, intbc, transition): mode segment_seq + total reads + distinct count.
    consensus = (
        counts
        .group_by(["cbc", "intbc", "start_meta", "end_meta"])
        .agg(
            pl.col("n").sum().alias("n_reads"),
            pl.col("segment_seq").sort_by("n", descending=True).first().alias("consensus_seq"),
            pl.len().alias("n_distinct_segs"),
        )
    )
    return consensus


# ---------------------------------------------------------------------------
# Chain-selection strategies for per-(cell, intBC) consensus
# ---------------------------------------------------------------------------


CHAIN_STRATEGIES = (
    "per_transition_mode",   # baseline; independent transition modes (may produce Frankenstein chains)
    "modal_chain",           # most-frequent observed chain across UMIs (guaranteed observed)
    "graph_max_weight",      # max-edge-weight path through (transition, consensus) DAG
    "viterbi_with_prior",    # graph_max_weight regularised by per-intBC bulk-pattern frequencies
)


def _per_umi_canonical_consensuses(
    parsed_reads_ldf: pl.LazyFrame,
    assembled_ldf: pl.LazyFrame,
    cassette_type: str,
    intbc_col: str = "intbc_assigned",
) -> pl.DataFrame:
    """Materialise per-UMI canonical-only consensus rows.

    Output schema:
        cbc, intbc, umi, start_meta, end_meta, consensus_seq, _n_segments
    """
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
    """Independent mode per transition. n_reads = sum of contributing reads."""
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


def _chain_key_per_umi(per_umi: pl.DataFrame) -> pl.DataFrame:
    """Per (cbc, intbc, umi), encode the chain as a canonical string."""
    return (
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


def _strategy_modal_chain(per_umi: pl.DataFrame) -> pl.DataFrame:
    """Most-frequent UMI chain. n_reads = sum of segments from supporting UMIs only."""
    keys = _chain_key_per_umi(per_umi)

    # Best chain per (cbc, intbc) — ties broken by total UMI reads.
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

    # UMIs that contributed to the modal chain.
    modal_umis = keys.join(
        chain_stats, on=["cbc", "intbc"], how="inner"
    ).filter(pl.col("chain_key") == pl.col("modal_chain_key"))

    # Per-transition consensus from those UMIs (modal segment within the chain support).
    contributing = per_umi.join(
        modal_umis.select(["cbc", "intbc", "umi"]), on=["cbc", "intbc", "umi"], how="inner"
    )
    return _strategy_per_transition_mode(contributing)


def _strategy_graph_path(
    per_umi: pl.DataFrame,
    cassette_type: str,
    bulk_priors: pl.DataFrame | None = None,
    use_prior: bool = False,
) -> pl.DataFrame:
    """Per (cbc, intbc), find max-weighted path from CASSETTE_START to CASSETTE_END
    through a META-state DAG.

    Nodes  = META states (CASSETTE_START, META01, ..., META0K, CASSETTE_END).
    Edges  = (start_meta, end_meta, consensus_seq) tuples observed in any UMI;
             edge weight = log(# UMIs with this exact triplet). Skip edges
             (e.g. META01 → META03) are first-class: a path may use any subset
             of available edges.

    With `use_prior=True`, edges are additionally weighted by `log(n_umis_max)`
    from the per-intBC validated reference (`bulk_priors`); edges absent from
    the reference get a low default (`EPS_PRIOR`). This is the Viterbi-style
    Bayesian regularisation.
    """
    import numpy as np
    from collections import defaultdict

    canon_states = canonical_metas(cassette_type)   # [_CASSETTE_START_, META01, ..., META04, _CASSETTE_END_]
    state_idx = {s: i for i, s in enumerate(canon_states)}
    N = len(canon_states)

    log_prior: dict[tuple[str, str, str, str], float] = {}
    if use_prior and bulk_priors is not None:
        for row in bulk_priors.iter_rows(named=True):
            key = (row["intbc"], row["start_meta"], row["end_meta"], row["consensus_seq"])
            log_prior[key] = float(np.log(max(row["n_umis_max"], 1)))
    # Edges absent from the validated reference get a neutral prior (0) rather
    # than a hard penalty — otherwise viterbi rejects every pair whose intBC is
    # not in the bulk-validated set, which loses information rather than adds it.
    EPS_PRIOR = 0.0

    out_rows = []
    grouped = per_umi.group_by(["cbc", "intbc"])
    for (cbc, intbc), grp in grouped:
        # edges[(s_idx, e_idx)] -> {consensus -> set(umis)}
        edges: dict[tuple[int, int], dict[str, set]] = defaultdict(lambda: defaultdict(set))
        # (s_idx, e_idx, consensus, umi) -> _n_segments  for fast read-count lookup
        edge_umi_reads: dict[tuple[int, int, str, str], int] = {}
        for r in grp.iter_rows(named=True):
            sm, em, c, u = r["start_meta"], r["end_meta"], r["consensus_seq"], r["umi"]
            if sm not in state_idx or em not in state_idx:
                continue
            si, ei = state_idx[sm], state_idx[em]
            if ei <= si:
                continue   # discard backward / self-loop transitions
            edges[(si, ei)][c].add(u)
            k = (si, ei, c, u)
            edge_umi_reads[k] = edge_umi_reads.get(k, 0) + r["_n_segments"]

        if not edges:
            continue

        # Forward DP: best_score[node] = max log-weight path ending at node,
        # allowing paths to start at ANY state (the reads might cover only the
        # interior of the cassette).
        best_score = [0.0] * N
        backptr: list[tuple[int, str] | None] = [None] * N

        for s in range(N):
            if best_score[s] == -np.inf:
                continue
            for (ss, ee), conses in edges.items():
                if ss != s:
                    continue
                for c, umis in conses.items():
                    # Laplace-smoothed log so single-UMI edges still contribute
                    # positive weight; longer paths thereby accumulate score.
                    edge_weight = float(np.log(len(umis) + 1))
                    if use_prior:
                        edge_weight += log_prior.get(
                            (intbc, canon_states[ss], canon_states[ee], c), EPS_PRIOR
                        )
                    cand = best_score[s] + edge_weight
                    if cand > best_score[ee]:
                        best_score[ee] = cand
                        backptr[ee] = (s, c)

        # Path ends at the highest-scoring state; reconstruct backwards.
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


def aggregate_chain_per_cell_intbc(
    parsed_reads_ldf: pl.LazyFrame,
    assembled_ldf: pl.LazyFrame,
    cassette_type: str,
    strategy: str = "per_transition_mode",
    bulk_reference_df: pl.DataFrame | None = None,
    intbc_col: str = "intbc_assigned",
) -> pl.DataFrame:
    """Per-(cell, intBC) consensus chain via one of the chain-selection strategies.

    All strategies produce the same output schema:
        cbc, intbc, start_meta, end_meta, consensus_seq, n_reads, n_distinct_segs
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
        if bulk_reference_df is None:
            raise ValueError("viterbi_with_prior requires bulk_reference_df")
        return _strategy_graph_path(per_umi, cassette_type, bulk_priors=bulk_reference_df, use_prior=True)
    raise AssertionError("unreachable")


def compute_modal_chain_support(
    assembled_ldf: pl.LazyFrame,
    parsed_reads_ldf: pl.LazyFrame,
    cassette_type: str,
    intbc_col: str = "intbc_assigned",
) -> pl.LazyFrame:
    """Per (cell, intBC), measure how well the per-transition modal consensus
    is anchored in the contributing UMIs.

    The per-(cell, intBC) consensus we use elsewhere takes the modal segment
    independently per transition. That construction can yield a chain that no
    single UMI of the (cell, intBC) actually exhibits — a "chain-level
    Frankenstein" — when the UMIs split into multiple distinct chains and the
    transition-wise modes happen to come from different subsets.

    This function tests for that condition. For each (cell, intBC):
      1. Compute the per-(cbc, intbc, transition) modal consensus_seq.
      2. For each contributing UMI, check whether its consensus matches the
         modal at EVERY canonical transition the UMI covers.
      3. Report the fraction of UMIs that agree with the modal everywhere
         they cover.

    Output columns:
        cbc, intbc, n_umis, n_umis_matching_modal, modal_chain_support
    where `modal_chain_support = n_umis_matching_modal / n_umis`.
    A value near 1.0 means the modal chain is supported by most UMIs.
    A value near 0.0 means the modal chain is a Frankenstein and the (cell,
    intBC) pair is internally inconsistent — strong chimera evidence.
    """
    canon = canonical_metas(cassette_type)

    umi_lookup = (
        parsed_reads_ldf
        .filter(pl.col(intbc_col).is_not_null())
        .select(["sbc", "umi", "cbc", pl.col(intbc_col).alias("intbc")])
        .unique(subset=["sbc", "umi"], keep="first")
    )

    # Per-UMI canonical-restricted consensus: (cbc, intbc, umi, transition, consensus_seq).
    per_umi = (
        assembled_ldf
        .filter(pl.col("start_meta").is_in(canon) & pl.col("end_meta").is_in(canon))
        .join(umi_lookup, on=["sbc", "umi"], how="inner")
        .select(["cbc", "intbc", "umi", "start_meta", "end_meta", "consensus_seq"])
    )

    # Per-(cell, intbc, transition) modal consensus.
    modal_per_transition = (
        per_umi
        .group_by(["cbc", "intbc", "start_meta", "end_meta", "consensus_seq"])
        .agg(pl.len().alias("n"))
        .group_by(["cbc", "intbc", "start_meta", "end_meta"])
        .agg(
            pl.col("consensus_seq").sort_by("n", descending=True).first().alias("modal_consensus_seq"),
        )
    )

    # Mark each UMI's transition row as agreeing with the modal at that transition.
    marked = per_umi.join(
        modal_per_transition,
        on=["cbc", "intbc", "start_meta", "end_meta"],
        how="left",
    ).with_columns(
        (pl.col("consensus_seq") == pl.col("modal_consensus_seq")).alias("matches_modal_here")
    )

    # Per (cbc, intbc, umi): true iff the UMI matches modal at every transition it covers.
    per_pair_umi = (
        marked
        .group_by(["cbc", "intbc", "umi"])
        .agg(
            pl.col("matches_modal_here").all().alias("umi_matches_modal_chain")
        )
    )

    return (
        per_pair_umi
        .group_by(["cbc", "intbc"])
        .agg(
            pl.len().alias("n_umis"),
            pl.col("umi_matches_modal_chain").sum().alias("n_umis_matching_modal"),
        )
        .with_columns(
            (pl.col("n_umis_matching_modal") / pl.col("n_umis")).alias("modal_chain_support")
        )
    )


def compute_supported_heterogeneity(
    segments_ldf: pl.LazyFrame,
    min_minority_support: int = 2,
) -> pl.LazyFrame:
    """Per (sbc, umi), count transitions with multiple supported segment variants.

    For each (umi, transition), group reads by segment_seq. A variant is
    "supported" if at least `min_minority_support` reads carry it. A transition
    is heterogeneous iff ≥ 2 supported variants exist there. Singleton variants
    (one read with a unique sequence) are treated as sequencing errors and
    excluded.

    Output columns:
        sbc, umi, n_transitions_observed, n_transitions_heterogeneous,
        max_supported_variants
    """
    per_variant = (
        segments_ldf
        .group_by(["sbc", "umi", "start_meta", "end_meta", "segment_seq"])
        .agg(pl.len().alias("n"))
    )
    per_transition = (
        per_variant
        .group_by(["sbc", "umi", "start_meta", "end_meta"])
        .agg(
            (pl.col("n") >= min_minority_support).sum().alias("n_supported_variants"),
        )
        .with_columns(
            (pl.col("n_supported_variants") >= 2).alias("is_heterogeneous"),
        )
    )
    return (
        per_transition
        .group_by(["sbc", "umi"])
        .agg(
            pl.len().alias("n_transitions_observed"),
            pl.col("is_heterogeneous").sum().alias("n_transitions_heterogeneous"),
            pl.col("n_supported_variants").max().alias("max_supported_variants"),
        )
    )


# ---------------------------------------------------------------------------
# Population background
# ---------------------------------------------------------------------------


def fit_per_position_frequencies(consensus_df: pl.DataFrame) -> pl.DataFrame:
    """Per-(transition, consensus_seq) population frequency across UMIs.

    Each UMI contributes its consensus once per transition. Frequency
    normalises within each (start_meta, end_meta) transition.
    """
    counts = (
        consensus_df.lazy()
        .group_by(["start_meta", "end_meta", "consensus_seq"])
        .agg(pl.len().alias("count"))
    )
    transition_totals = counts.group_by(["start_meta", "end_meta"]).agg(
        pl.col("count").sum().alias("transition_total")
    )
    return (
        counts
        .join(transition_totals, on=["start_meta", "end_meta"])
        .with_columns(
            (pl.col("count") / pl.col("transition_total")).alias("frequency")
        )
        .drop("transition_total")
        .sort(["start_meta", "end_meta", "frequency"], descending=[False, False, True])
        .collect()
    )


def fit_joint_patterns(
    consensus_df: pl.DataFrame,
    transitions: list[tuple[str, str]],
    top_k: int = 10000,
) -> pl.DataFrame:
    """Joint UMI consensus patterns across the supplied transitions.

    Pivots so each UMI is one row with one column per transition (carrying
    the consensus segment at that transition; null if the UMI has no
    coverage there). Groups by the joint pattern and keeps the top_k.
    """
    transition_labels = [f"{s}__{e}" for s, e in transitions]

    long_with_label = consensus_df.with_columns(
        (pl.col("start_meta") + pl.lit("__") + pl.col("end_meta")).alias("transition")
    ).filter(pl.col("transition").is_in(transition_labels))

    wide = long_with_label.pivot(
        on="transition",
        index=["sbc", "umi"],
        values="consensus_seq",
        aggregate_function="first",
    )

    pattern_cols = [c for c in transition_labels if c in wide.columns]
    if not pattern_cols:
        return pl.DataFrame({"frequency": []})

    counts = (
        wide
        .group_by(pattern_cols)
        .len()
        .rename({"len": "count"})
        .sort("count", descending=True)
        .head(top_k)
    )
    total = counts["count"].sum()
    return counts.with_columns((pl.col("count") / total).alias("frequency"))


# ---------------------------------------------------------------------------
# Per-UMI scoring
# ---------------------------------------------------------------------------


def score_stage1(
    consensus_df: pl.DataFrame,
    per_position_freqs: pl.DataFrame,
    eps: float = 1e-9,
) -> pl.DataFrame:
    """Per-UMI S_indep = product of per-position consensus frequencies.

    Output columns: sbc, umi, n_covered_transitions, log_s_indep.
    """
    freq_lookup = per_position_freqs.select(
        ["start_meta", "end_meta", "consensus_seq", "frequency"]
    ).lazy()

    joined = consensus_df.lazy().join(
        freq_lookup,
        on=["start_meta", "end_meta", "consensus_seq"],
        how="left",
    ).with_columns(
        pl.col("frequency").fill_null(eps).log().alias("log_freq")
    )

    return (
        joined
        .group_by(["sbc", "umi"])
        .agg(
            pl.col("log_freq").sum().alias("log_s_indep"),
            pl.len().alias("n_covered_transitions"),
        )
        .collect()
    )


def score_stage2_uchime(
    consensus_df: pl.DataFrame,
    joint_patterns: pl.DataFrame,
    transitions: list[tuple[str, str]],
    eps: float = 1e-9,
    chunk_size: int = 50_000,
) -> pl.DataFrame:
    """UCHIME-style joint break-point check on UMI consensus patterns.

    For each UMI covering all `transitions`, compute:
      S_single = max_p f(parent p matches UMI's pattern at every t).
      S_chimera(b) = max over (prefix-parent, suffix-parent) pairs of
                     f(prefix matches UMI's pattern on t<b)
                     * f(suffix matches UMI's pattern on t>=b).
      r_uchime = max_b S_chimera(b) / S_single.

    UMIs that don't cover all transitions are absent (Stage 2 cannot apply
    without a complete pattern).

    Output columns: sbc, umi, log_r_uchime, best_break_idx.
    """
    transition_labels = [f"{s}__{e}" for s, e in transitions]
    M = len(transition_labels)
    if M < 3:
        return pl.DataFrame(
            {"sbc": [], "umi": [], "log_r_uchime": [], "best_break_idx": []},
            schema={
                "sbc": pl.String,
                "umi": pl.String,
                "log_r_uchime": pl.Float64,
                "best_break_idx": pl.Int64,
            },
        )

    long_with_label = consensus_df.with_columns(
        (pl.col("start_meta") + pl.lit("__") + pl.col("end_meta")).alias("transition")
    ).filter(pl.col("transition").is_in(transition_labels))

    wide = long_with_label.pivot(
        on="transition",
        index=["sbc", "umi"],
        values="consensus_seq",
        aggregate_function="first",
    )

    # Pad with nulls for any canonical transition the data didn't produce
    # (otherwise drop_nulls(subset=...) raises ColumnNotFoundError).
    for label in transition_labels:
        if label not in wide.columns:
            wide = wide.with_columns(pl.lit(None).cast(pl.String).alias(label))

    full_cover = wide.drop_nulls(subset=transition_labels)
    if full_cover.height == 0:
        return pl.DataFrame(
            {"sbc": [], "umi": [], "log_r_uchime": [], "best_break_idx": []},
            schema={
                "sbc": pl.String,
                "umi": pl.String,
                "log_r_uchime": pl.Float64,
                "best_break_idx": pl.Int64,
            },
        )

    parents = joint_patterns.with_columns(
        pl.col("frequency").log().alias("log_f")
    )
    parent_log_freqs = parents["log_f"].to_numpy()
    parent_segs = {col: parents[col].to_numpy() for col in transition_labels}

    import numpy as np

    umi_segs = {col: full_cover[col].to_numpy() for col in transition_labels}
    n_umis = full_cover.height
    n_parents = len(parents)

    log_eps = float(np.log(eps))

    log_s_single = np.full(n_umis, log_eps, dtype=np.float64)
    log_r = np.full(n_umis, -np.inf, dtype=np.float64)
    best_break = np.full(n_umis, -1, dtype=np.int64)

    for start in range(0, n_umis, chunk_size):
        stop = min(start + chunk_size, n_umis)
        umi_chunk_segs = {col: umi_segs[col][start:stop] for col in transition_labels}
        n_chunk = stop - start

        match_full = np.ones((n_parents, n_chunk), dtype=bool)
        for col in transition_labels:
            match_full &= parent_segs[col][:, None] == umi_chunk_segs[col][None, :]
        for r in range(n_chunk):
            matching = np.where(match_full[:, r])[0]
            if matching.size > 0:
                log_s_single[start + r] = parent_log_freqs[matching].max()

        for b in range(1, M):
            prefix_cols = transition_labels[:b]
            suffix_cols = transition_labels[b:]

            prefix_match = np.ones((n_parents, n_chunk), dtype=bool)
            for col in prefix_cols:
                prefix_match &= parent_segs[col][:, None] == umi_chunk_segs[col][None, :]
            suffix_match = np.ones((n_parents, n_chunk), dtype=bool)
            for col in suffix_cols:
                suffix_match &= parent_segs[col][:, None] == umi_chunk_segs[col][None, :]

            for r in range(n_chunk):
                pref = np.where(prefix_match[:, r])[0]
                suff = np.where(suffix_match[:, r])[0]
                if pref.size == 0 or suff.size == 0:
                    continue
                log_s_chimera = parent_log_freqs[pref].max() + parent_log_freqs[suff].max()
                log_r_b = log_s_chimera - log_s_single[start + r]
                if log_r_b > log_r[start + r]:
                    log_r[start + r] = log_r_b
                    best_break[start + r] = b

    return pl.DataFrame(
        {
            "sbc": full_cover["sbc"].to_list(),
            "umi": full_cover["umi"].to_list(),
            "log_r_uchime": log_r.tolist(),
            "best_break_idx": best_break.tolist(),
        }
    )


def combine_chimera_score(
    s_indep_df: pl.DataFrame,
    r_uchime_df: pl.DataFrame,
    stage1_quantiles: tuple[float, float] = (0.1, 0.9),
    sigmoid_midpoint: float | None = None,
    sigmoid_slope: float = 1.0,
) -> pl.DataFrame:
    """Route per-UMI Stage-1 scores into a final p_chimera.

    - Top tail of `log_s_indep` (very common patterns) → `p_chimera = 0`.
    - Bottom tail (very rare patterns, likely real but unusual) → `p_chimera = 0`.
    - Middle band → `p_chimera = sigmoid(slope * (log_r_uchime - midpoint))`.
      `sigmoid_midpoint`, if None, defaults to the median `log_r_uchime`
      among Stage-2 UMIs.
    - UMIs not covered by Stage 2 (incomplete canonical coverage) keep
      `p_chimera = 0`.
    """
    if s_indep_df.height == 0:
        return s_indep_df.with_columns(
            pl.lit(0.0).alias("p_chimera"),
            pl.lit("none").alias("stage_used"),
        )

    lo_q, hi_q = stage1_quantiles
    lo_cut = s_indep_df["log_s_indep"].quantile(lo_q)
    hi_cut = s_indep_df["log_s_indep"].quantile(hi_q)

    routed = s_indep_df.with_columns(
        pl.when(pl.col("log_s_indep") >= hi_cut)
        .then(pl.lit("top_tail"))
        .when(pl.col("log_s_indep") <= lo_cut)
        .then(pl.lit("bottom_tail"))
        .otherwise(pl.lit("stage2"))
        .alias("stage_used")
    ).join(r_uchime_df, on=["sbc", "umi"], how="left")

    stage2_scores = routed.filter(pl.col("stage_used") == "stage2")["log_r_uchime"]
    if sigmoid_midpoint is None:
        if stage2_scores.drop_nulls().len() > 0:
            sigmoid_midpoint = float(stage2_scores.median())
        else:
            sigmoid_midpoint = 0.0

    return routed.with_columns(
        pl.when(pl.col("stage_used") != "stage2")
        .then(0.0)
        .when(pl.col("log_r_uchime").is_null())
        .then(0.0)
        .otherwise(
            1.0
            / (
                1.0
                + (-sigmoid_slope * (pl.col("log_r_uchime") - sigmoid_midpoint)).exp()
            )
        )
        .alias("p_chimera")
    )
