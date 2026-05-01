# %% [markdown]
# # 07 — Score SCs against validated bulk reference
#
# For each SC (cell, intBC) pair, compute two complementary signals:
#   1. **canonical_fraction**: fraction of the pair's reads on consecutive
#      canonical transitions vs path-skip transitions. High = real molecule
#      shape, low = PCR chimera / template-switching shape.
#   2. **validated_match_fraction**: fraction of the pair's reads whose
#      (transition, consensus_seq) matches the validated bulk reference
#      (built in 06). High = the pair's content is part of the bulk pool's
#      real-molecule vocabulary; low = SC-specific or unusual.
#
# Combined into a per-(cell, intBC) "looks-like-real-bulk-molecule" score.
# Compare distributions across scc_6_6 (worst) and s3_3c (better) to confirm
# the quality gradient at the (cell, intBC) level.

# %%
from pathlib import Path
import polars as pl

from analyses.bayes_chimera.chimera_scorer import (
    canonical_path_transitions,
    canonical_metas,
    aggregate_segments_by_cell_intbc,
)

NY_ROOT = Path("/archive/users/pedro/ny")
BG_OUT = Path("/archive/users/pedro/ny/bayes_chimera_bg")
OUT = Path("/archive/users/pedro/ny/bayes_chimera_sc_validated")
OUT.mkdir(parents=True, exist_ok=True)

CASSETTE_TYPE = "5mer"
SC_SAMPLES = ["scc_6_6", "s3_3c"]


def parsed_reads_path(sample: str) -> Path:
    return NY_ROOT / sample / "parsed_reads.arrow"


def segments_path(sample: str) -> Path:
    primary = NY_ROOT / sample / "intermediate" / "segments_debug.parquet"
    if primary.exists():
        return primary
    return NY_ROOT / sample / "pre_intbc_20260419_intermediate" / "segments_debug.parquet"


# %% [markdown]
# ## Load validated bulk reference

# %%
validated_freqs = pl.read_parquet(BG_OUT / "validated" / "per_position.parquet")
print(f"Validated per-position lookup: {validated_freqs.height:,} (transition, segment_seq) entries")

canon_consec = set(canonical_path_transitions(CASSETTE_TYPE))
canon_metas_set = canonical_metas(CASSETTE_TYPE)

# %% [markdown]
# ## Aggregate per (cell, intBC) per sample

# %%
per_cell_intbc: dict[str, pl.DataFrame] = {}
for sample in SC_SAMPLES:
    pr = pl.scan_ipc(parsed_reads_path(sample))
    seg = pl.scan_parquet(segments_path(sample))
    print(f"[aggregate] {sample}")
    cons = aggregate_segments_by_cell_intbc(pr, seg, CASSETTE_TYPE).collect()
    per_cell_intbc[sample] = cons
    n_pairs = cons.select(pl.struct(["cbc", "intbc"]).n_unique()).item()
    print(f"  {cons.height:,} (cbc, intbc, transition) rows from {n_pairs:,} (cbc, intbc) pairs")

# %% [markdown]
# ## Compute per-(cell, intBC) canonical_fraction and validated_match_fraction

# %%
def score_sample(cons: pl.DataFrame, validated_lookup: pl.DataFrame) -> pl.DataFrame:
    canon_lookup_set = canon_consec  # captured for the closure

    # Mark each (cell, intbc, transition) row.
    marked = cons.with_columns(
        pl.struct(["start_meta", "end_meta"]).map_elements(
            lambda s: (s["start_meta"], s["end_meta"]) in canon_lookup_set,
            return_dtype=pl.Boolean,
        ).alias("is_canonical_consec"),
    )

    # Validated match: transition's consensus_seq appears in validated reference
    # at the same transition.
    val = validated_lookup.select(
        ["start_meta", "end_meta", "consensus_seq", pl.lit(True).alias("_validated_match")]
    )
    marked = marked.join(
        val, on=["start_meta", "end_meta", "consensus_seq"], how="left"
    ).with_columns(pl.col("_validated_match").fill_null(False))

    return (
        marked.group_by(["cbc", "intbc"])
        .agg(
            pl.col("n_reads").sum().alias("total_reads"),
            pl.col("n_reads").filter(pl.col("is_canonical_consec")).sum().alias("canonical_reads"),
            pl.col("n_reads").filter(pl.col("_validated_match")).sum().alias("validated_match_reads"),
            pl.len().alias("n_transitions_covered"),
        )
        .with_columns(
            (pl.col("canonical_reads") / pl.col("total_reads")).alias("canonical_fraction"),
            (pl.col("validated_match_reads") / pl.col("total_reads")).alias("validated_match_fraction"),
        )
    )


per_pair_scores: dict[str, pl.DataFrame] = {}
for sample, cons in per_cell_intbc.items():
    print(f"[score] {sample}")
    per_pair_scores[sample] = score_sample(cons, validated_freqs)
    print(f"  scored {per_pair_scores[sample].height:,} (cell, intBC) pairs")

# %% [markdown]
# ## Quality-gradient diagnostics

# %%
print("\n=== Per-sample distributions (all (cell, intBC) pairs) ===")
for sample, scores in per_pair_scores.items():
    print(f"\n--- {sample} ---")
    print(f"n_pairs: {scores.height:,}")
    for col in ["canonical_fraction", "validated_match_fraction"]:
        v = scores[col]
        print(
            f"  {col}: median = {v.median():.3f}, mean = {v.mean():.3f}, "
            f"frac < 0.5 = {scores.filter(pl.col(col) < 0.5).height/scores.height:.3f}, "
            f"frac == 0 = {scores.filter(pl.col(col) == 0).height/scores.height:.3f}"
        )

# %% [markdown]
# ## Restrict to high-confidence pairs (≥ 5 reads)

# %%
print("\n=== Same distributions restricted to pairs with ≥ 5 reads ===")
for sample, scores in per_pair_scores.items():
    s5 = scores.filter(pl.col("total_reads") >= 5)
    print(f"\n--- {sample} (n = {s5.height:,}) ---")
    for col in ["canonical_fraction", "validated_match_fraction"]:
        v = s5[col]
        print(
            f"  {col}: median = {v.median():.3f}, mean = {v.mean():.3f}, "
            f"frac < 0.5 = {s5.filter(pl.col(col) < 0.5).height/max(s5.height,1):.3f}, "
            f"frac == 0 = {s5.filter(pl.col(col) == 0).height/max(s5.height,1):.3f}"
        )

# %% [markdown]
# ## Cell-level aggregation: chimera-heavy cells

# %%
print("\n=== Per-cell average canonical_fraction across intBCs (≥ 5 reads pairs only) ===")
for sample, scores in per_pair_scores.items():
    s5 = scores.filter(pl.col("total_reads") >= 5)
    per_cell = s5.group_by("cbc").agg(
        pl.col("canonical_fraction").mean().alias("mean_canon_frac"),
        pl.col("validated_match_fraction").mean().alias("mean_val_match"),
        pl.len().alias("n_intbcs"),
    )
    print(f"\n--- {sample} ({per_cell.height:,} cells) ---")
    print(f"  mean canon_frac: median = {per_cell['mean_canon_frac'].median():.3f}, mean = {per_cell['mean_canon_frac'].mean():.3f}")
    print(f"  mean val_match:  median = {per_cell['mean_val_match'].median():.3f}, mean = {per_cell['mean_val_match'].mean():.3f}")
    print(f"  intBCs per cell: median = {per_cell['n_intbcs'].median()}, mean = {per_cell['n_intbcs'].mean():.2f}")

# %% [markdown]
# ## Persist scored pairs

# %%
for sample, scores in per_pair_scores.items():
    out = OUT / f"{sample}__sc_validated_scored.parquet"
    scores.write_parquet(out)
    print(f"wrote {out}")
