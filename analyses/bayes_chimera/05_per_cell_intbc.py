# %% [markdown]
# # 05 — Cell-intBC level chimera detection (single-cell libraries)
#
# In SC libraries the natural unit is `(cell, intBC)` rather than UMI: each
# cell has many UMIs sharing the same integration sites, so pooling at the
# cell-intBC level recovers the multi-read coverage SC UMIs lack individually.
#
# Pipeline:
#   1. Aggregate `segments_debug.parquet` to `(cbc, intbc, transition)` using
#      `intbc_assigned` from `parsed_reads.arrow`.
#   2. Filter to well-covered (cell, intBC) pairs (≥ `MIN_READS_PER_TRANSITION`
#      reads at each transition).
#   3. Run Stage 1 + Stage 2 UCHIME against the combined-bulk parent set.
#   4. Report `p_chimera` distribution and quality gradient between scc_6_6
#      (worst) and s3_3c (better).

# %%
from pathlib import Path
import polars as pl

from analyses.bayes_chimera.chimera_scorer import (
    canonical_path_transitions,
    aggregate_segments_by_cell_intbc,
    filter_well_covered_umis,  # works on any (sbc, umi) keys; we'll repurpose
    fit_per_position_frequencies,
    fit_joint_patterns,
    score_stage1,
    score_stage2_uchime,
    combine_chimera_score,
)

NY_ROOT = Path("/archive/users/pedro/ny")
BG_OUT = Path("/archive/users/pedro/ny/bayes_chimera_bg")
CELL_OUT = Path("/archive/users/pedro/ny/bayes_chimera_per_cell_intbc")
CELL_OUT.mkdir(parents=True, exist_ok=True)

CASSETTE_TYPE = "5mer"
MIN_READS_PER_TRANSITION = 10
SC_SAMPLES = ["scc_6_6", "s3_3c"]


def parsed_reads_path(sample: str) -> Path:
    return NY_ROOT / sample / "parsed_reads.arrow"


def segments_path(sample: str) -> Path:
    primary = NY_ROOT / sample / "intermediate" / "segments_debug.parquet"
    if primary.exists():
        return primary
    return NY_ROOT / sample / "pre_intbc_20260419_intermediate" / "segments_debug.parquet"


# %% [markdown]
# ## Aggregate per (cell, intBC) per transition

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
# ## Filter to well-covered (cell, intBC) pairs

# %%
well_covered: dict[str, pl.DataFrame] = {}
for sample, cons in per_cell_intbc.items():
    keys_per_pair = (
        cons.group_by(["cbc", "intbc"])
        .agg(pl.col("n_reads").min().alias("min_reads_per_transition"),
             pl.len().alias("n_canon_transitions"))
    )
    well_keys = keys_per_pair.filter(pl.col("min_reads_per_transition") >= MIN_READS_PER_TRANSITION).select(["cbc", "intbc"])
    wc = cons.join(well_keys, on=["cbc", "intbc"], how="inner")
    well_covered[sample] = wc
    n_pairs_kept = well_keys.height
    n_full_cover = wc.group_by(["cbc", "intbc"]).agg(pl.len().alias("n")).filter(pl.col("n") >= 5).height
    print(f"{sample}: {n_pairs_kept:,} (cell, intBC) pairs with ≥ {MIN_READS_PER_TRANSITION} reads/transition")
    print(f"  of those, {n_full_cover:,} cover all 5 canonical transitions")

# %% [markdown]
# ## Reshape to the column schema score_* expects: (sbc, umi) → use (cbc, intbc) here

# %%
# score_stage1 / score_stage2_uchime expect "sbc" and "umi" group keys. Repurpose
# them: cbc → sbc, intbc → umi. Cleaner than refactoring the scoring functions.
def to_score_input(df: pl.DataFrame) -> pl.DataFrame:
    return df.rename({"cbc": "sbc", "intbc": "umi"}).select(
        ["sbc", "umi", "start_meta", "end_meta", "consensus_seq"]
    )


# %% [markdown]
# ## Score against combined-bulk background

# %%
transitions = canonical_path_transitions(CASSETTE_TYPE)
combined_freqs = pl.read_parquet(BG_OUT / "combined" / "per_position.parquet")
combined_joint = pl.read_parquet(BG_OUT / "combined" / "joint_patterns.parquet")

scores: dict[str, pl.DataFrame] = {}
for sample, wc in well_covered.items():
    print(f"[score] {sample}")
    score_input = to_score_input(wc)
    s1 = score_stage1(score_input, combined_freqs)
    s2 = score_stage2_uchime(score_input, combined_joint, transitions)
    scored = (
        combine_chimera_score(s1, s2)
        .rename({"sbc": "cbc", "umi": "intbc"})
        .with_columns(pl.lit(sample).alias("sample"))
    )
    scores[sample] = scored

# %% [markdown]
# ## Stage 2 score availability and distribution

# %%
print("\n=== Stage 2 score availability per sample ===")
for sample, scored in scores.items():
    s2 = scored.filter(pl.col("log_r_uchime").is_not_null())
    print(f"{sample}: {s2.height:,} (cell, intBC) pairs with Stage 2 score")
    if s2.height > 0:
        print(s2.select("log_r_uchime").describe())

# %% [markdown]
# ## Quality-gradient diagnostic

# %%
print("\n=== Mean p_chimera (well-covered cell-intBC pairs, combined-bulk background) ===")
for sample, scored in scores.items():
    print(
        f"{sample}: mean p_chimera = {scored['p_chimera'].mean():.4f}, "
        f"median = {scored['p_chimera'].median():.4f}, "
        f"max = {scored['p_chimera'].max():.4f}, "
        f"n = {scored.height:,}"
    )

# %% [markdown]
# ## Persist scored cell-intBCs

# %%
for sample, scored in scores.items():
    out = CELL_OUT / f"{sample}__per_cell_intbc.parquet"
    scored.write_parquet(out)
    print(f"wrote {out}")
