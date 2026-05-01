# %% [markdown]
# # 04 — Method validation on well-covered UMIs (≥3 reads per transition)
#
# Restricts every sample to UMIs whose every transition is backed by `_n_segments
# ≥ 3`. For these UMIs, the de Bruijn assembly's error correction is reliable
# and any surviving disagreement is real chimera evidence.
#
# Two questions:
#   1. **Method validation.** On bulk libraries (where most UMIs are real),
#      does Stage 2 UCHIME show a usable distribution of `log_r_uchime`? If so,
#      the approach is sound.
#   2. **Quality gradient.** On the well-covered subsets of s3_3c (better) and
#      scc_6_6 (worst), does the per-UMI `p_chimera` differ as expected?
#
# Also re-evaluates the within-UMI heterogeneity signal using
# `compute_supported_heterogeneity` (singleton variants treated as errors,
# only ≥2-read variants count). Earlier this signal was 94% positive due to
# noise; restricted to multi-read UMIs with the supported-variant rule, it
# should now reflect real chimerism.

# %%
from pathlib import Path
import polars as pl

from analyses.bayes_chimera.chimera_scorer import (
    canonical_path_transitions,
    filter_to_canonical,
    filter_well_covered_umis,
    compute_supported_heterogeneity,
    fit_per_position_frequencies,
    fit_joint_patterns,
    score_stage1,
    score_stage2_uchime,
    combine_chimera_score,
)

NY_ROOT = Path("/archive/users/pedro/ny")
BG_OUT = Path("/archive/users/pedro/ny/bayes_chimera_bg")
VALID_OUT = Path("/archive/users/pedro/ny/bayes_chimera_validation")
VALID_OUT.mkdir(parents=True, exist_ok=True)

CASSETTE_TYPE = "5mer"
MIN_NSEG = 3

ALL_SAMPLES = ["4T1_11", "F7_1_FACS", "Fpp4", "scc_6_6", "s3_3c"]


def assembled_path(sample: str) -> Path:
    primary = NY_ROOT / sample / "intermediate" / "assembled_debug.parquet"
    if primary.exists():
        return primary
    return NY_ROOT / sample / "pre_intbc_20260419_intermediate" / "assembled_debug.parquet"


def segments_path(sample: str) -> Path:
    primary = NY_ROOT / sample / "intermediate" / "segments_debug.parquet"
    if primary.exists():
        return primary
    return NY_ROOT / sample / "pre_intbc_20260419_intermediate" / "segments_debug.parquet"


# %% [markdown]
# ## Build the well-covered subset per sample

# %%
well_covered: dict[str, pl.DataFrame] = {}

for sample in ALL_SAMPLES:
    p = assembled_path(sample)
    if not p.exists():
        print(f"[skip] {sample}: {p} not found")
        continue
    asm = filter_to_canonical(pl.scan_parquet(p), CASSETTE_TYPE)
    wc = (
        filter_well_covered_umis(asm, min_n_segments=MIN_NSEG)
        .select(["sbc", "umi", "start_meta", "end_meta", "consensus_seq", "_n_segments"])
        .collect()
    )
    well_covered[sample] = wc
    n_umis = wc["umi"].n_unique()
    print(f"{sample}: {wc.height:,} rows, {n_umis:,} well-covered UMIs (>={MIN_NSEG} reads/transition)")

# %% [markdown]
# ## Coverage breakdown of well-covered UMIs (canonical transitions covered)

# %%
print()
for sample, wc in well_covered.items():
    per_umi = wc.group_by(["sbc", "umi"]).agg(pl.len().alias("n"))
    hist = per_umi.group_by("n").agg(pl.len().alias("n_umis")).sort("n")
    n_full = per_umi.filter(pl.col("n") >= 5).height
    n_total = per_umi.height
    print(f"{sample}: {n_total:,} well-covered UMIs, {n_full:,} cover all 5 transitions ({100*n_full/max(n_total,1):.1f}%)")

# %% [markdown]
# ## Stage 1 + Stage 2 against the combined-bulk background

# %%
transitions = canonical_path_transitions(CASSETTE_TYPE)
combined_freqs = pl.read_parquet(BG_OUT / "combined" / "per_position.parquet")
combined_joint = pl.read_parquet(BG_OUT / "combined" / "joint_patterns.parquet")

scores: dict[str, pl.DataFrame] = {}
for sample, wc in well_covered.items():
    print(f"[score] {sample}")
    s1 = score_stage1(wc, combined_freqs)
    s2 = score_stage2_uchime(wc, combined_joint, transitions)
    scored = combine_chimera_score(s1, s2).with_columns(pl.lit(sample).alias("sample"))
    scores[sample] = scored

# %% [markdown]
# ## Stage 2 distribution: does UCHIME have signal?

# %%
print("\n=== Stage 2 score availability per sample ===")
for sample, scored in scores.items():
    s2 = scored.filter(pl.col("log_r_uchime").is_not_null())
    print(f"{sample}: {s2.height:,} UMIs with Stage 2 score")
    if s2.height > 0:
        print(s2.select("log_r_uchime").describe())

# %% [markdown]
# ## Quality-gradient: mean p_chimera per sample

# %%
print("\n=== Mean p_chimera (well-covered UMIs, combined-bulk background) ===")
for sample, scored in scores.items():
    print(
        f"{sample}: mean p_chimera = {scored['p_chimera'].mean():.4f}, "
        f"median = {scored['p_chimera'].median():.4f}, "
        f"max = {scored['p_chimera'].max():.4f}, "
        f"n_umis = {scored.height:,}"
    )

# %% [markdown]
# ## Within-UMI heterogeneity (noise-suppressed) on the well-covered subset

# %%
print("\n=== Supported within-UMI heterogeneity (min_minority_support=2) ===")
het: dict[str, pl.DataFrame] = {}
for sample, wc in well_covered.items():
    seg_path = segments_path(sample)
    if not seg_path.exists():
        print(f"[skip] {sample}: {seg_path} not found")
        continue
    well_keys = wc.select(["sbc", "umi"]).unique().lazy()
    seg = pl.scan_parquet(seg_path)
    seg = filter_to_canonical(seg, CASSETTE_TYPE)
    seg_wc = seg.join(well_keys, on=["sbc", "umi"], how="inner")
    het_df = compute_supported_heterogeneity(seg_wc, min_minority_support=2).collect()
    het[sample] = het_df
    n_total = het_df.height
    n_het = het_df.filter(pl.col("n_transitions_heterogeneous") > 0).height
    print(f"{sample}: {n_het:,} of {n_total:,} well-covered UMIs heterogeneous ({100*n_het/max(n_total,1):.2f}%)")

# %% [markdown]
# ## Combined view: chimera score and heterogeneity together

# %%
print("\n=== Per-sample summary table ===")
rows = []
for sample in well_covered:
    scored = scores[sample]
    h = het.get(sample)
    n_het = (
        h.filter(pl.col("n_transitions_heterogeneous") > 0).height if h is not None else None
    )
    s2_count = scored.filter(pl.col("log_r_uchime").is_not_null()).height
    rows.append({
        "sample": sample,
        "n_well_covered": scored.height,
        "n_with_stage2_score": s2_count,
        "mean_p_chimera": scored["p_chimera"].mean(),
        "n_heterogeneous": n_het,
    })
print(pl.DataFrame(rows))

# %% [markdown]
# ## Persist results

# %%
for sample, scored in scores.items():
    scored.write_parquet(VALID_OUT / f"{sample}__well_covered_scored.parquet")
for sample, h in het.items():
    h.write_parquet(VALID_OUT / f"{sample}__well_covered_heterogeneity.parquet")
print(f"wrote {VALID_OUT}")
