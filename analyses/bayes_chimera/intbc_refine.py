"""Per-UMI intBC re-assignment using the bulk per-intBC validated reference.

Replaces the upstream count-vote (`intbc_assigned`) with a sequence-content
vote: for each UMI, look up its assembled `(transition, consensus_seq)`
entries in the bulk reference and tally which intBC's catalog they match.
The intBC with the most matching transitions wins.

Works at the per-UMI level (not per (cell, intBC)). Output is a refined
intBC per UMI plus diagnostic columns (n_supporting_transitions, score).

Validation: compare refined assignments against the gold-standard cell-line
consistency truth (see 14_intbc_refine_pilot.py).
"""

from __future__ import annotations

from collections import Counter, defaultdict
from typing import Optional

import polars as pl

from analyses.bayes_chimera.chimera_scorer import (
    canonical_metas,
    canonical_path_transitions,
)


def _per_umi_canonical(
    parsed_reads_ldf: pl.LazyFrame,
    assembled_ldf: pl.LazyFrame,
    cassette_type: str,
    intbc_col: str = "intbc_assigned",
) -> pl.DataFrame:
    """Materialise per-UMI canonical-restricted segments enriched with cbc + intbc_assigned."""
    canon = canonical_metas(cassette_type)
    umi_lookup = (
        parsed_reads_ldf
        .select(["sbc", "umi", "cbc", pl.col(intbc_col).alias("intbc_assigned")])
        .unique(subset=["sbc", "umi"], keep="first")
    )
    return (
        assembled_ldf
        .filter(pl.col("start_meta").is_in(canon) & pl.col("end_meta").is_in(canon))
        .join(umi_lookup, on=["sbc", "umi"], how="inner")
        .select(["cbc", "umi", "intbc_assigned", "start_meta", "end_meta", "consensus_seq", "_n_segments"])
        .collect()
    )


def refine_intbc_per_umi(
    parsed_reads_ldf: pl.LazyFrame,
    assembled_ldf: pl.LazyFrame,
    bulk_reference_df: pl.DataFrame,
    cassette_type: str,
    intbc_col: str = "intbc_assigned",
) -> pl.DataFrame:
    """Re-assign intBC per UMI by sequence-content match to the bulk reference.

    Algorithm:
      1. Invert the bulk reference into a (transition, consensus_seq) → {intbcs}
         lookup. This says "which intBCs in the bulks have this exact consensus
         at this transition".
      2. Per UMI, for each canonical transition it covers, look up the inverted
         table to find which bulk-known intBCs claim its consensus_seq. Tally
         votes per candidate intBC.
      3. The intBC with the most votes is the refined assignment. Ties are
         broken in favour of the count-vote `intbc_assigned` if it tied, else
         lexicographically.
      4. UMIs whose top vote is 0 (no transitions matched any bulk reference
         entry) get `intbc_refined = None` (unassignable).

    Output columns:
        cbc, umi, intbc_assigned, intbc_refined,
        n_transitions_observed, n_transitions_supporting_refined,
        refine_score (= n_transitions_supporting_refined / n_transitions_observed)
    """
    per_umi = _per_umi_canonical(parsed_reads_ldf, assembled_ldf, cassette_type, intbc_col)

    # Build inverted reference once.
    inv: dict[tuple[str, str, str], set[str]] = defaultdict(set)
    for row in bulk_reference_df.iter_rows(named=True):
        key = (row["start_meta"], row["end_meta"], row["consensus_seq"])
        inv[key].add(row["intbc"])

    # Group per (cbc, umi) and tally votes.
    out_rows = []
    for (cbc, umi), grp in per_umi.group_by(["cbc", "umi"]):
        intbc_assigned = grp["intbc_assigned"][0]
        votes: Counter = Counter()
        n_transitions = 0
        for r in grp.iter_rows(named=True):
            n_transitions += 1
            key = (r["start_meta"], r["end_meta"], r["consensus_seq"])
            for b in inv.get(key, ()):
                votes[b] += 1

        if not votes:
            refined = None
            top_vote = 0
        else:
            top_vote = max(votes.values())
            top_intbcs = [b for b, v in votes.items() if v == top_vote]
            # Tiebreak: prefer the original count-vote assignment if it's tied.
            if intbc_assigned in top_intbcs:
                refined = intbc_assigned
            else:
                refined = sorted(top_intbcs)[0]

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


def reassignment_summary(refined_df: pl.DataFrame) -> dict[str, int | float]:
    """Aggregate stats: how many UMIs changed intBC, were dropped, kept the same."""
    n_total = refined_df.height
    n_unassigned = refined_df.filter(pl.col("intbc_refined").is_null()).height
    n_changed = refined_df.filter(
        pl.col("intbc_refined").is_not_null()
        & (pl.col("intbc_refined") != pl.col("intbc_assigned"))
    ).height
    n_unchanged = refined_df.filter(
        pl.col("intbc_refined") == pl.col("intbc_assigned")
    ).height
    return {
        "n_total_umis": n_total,
        "n_unchanged": n_unchanged,
        "n_changed": n_changed,
        "n_unassignable": n_unassigned,
        "frac_changed": n_changed / max(n_total, 1),
        "frac_unassignable": n_unassigned / max(n_total, 1),
    }
