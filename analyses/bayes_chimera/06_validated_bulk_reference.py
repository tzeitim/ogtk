# %% [markdown]
# # 06 — Build a chimera-cleaned bulk reference
#
# Combines outputs from 04 (per-UMI UCHIME scores on bulks) with
# `canonical_fraction` to filter out chimeric bulk UMIs. The surviving UMIs
# are the validated "real molecule" reference for SC scoring.
#
# Filter: keep UMIs with `p_chimera < P_CHIMERA_MAX` AND `canonical_fraction >=
# CANONICAL_FRAC_MIN`. Both gates required:
# - `p_chimera`: only defined for full-coverage UMIs that went through Stage 2.
# - `canonical_fraction`: defined for every UMI; catches the chimeras Stage 2
#   missed because they lacked full coverage (e.g., 4T1_11's pure-skip 11.5%).
#
# Persists per-position frequencies and joint patterns from the validated
# subset to `bayes_chimera_bg/validated/`.

# %%
from pathlib import Path
import polars as pl

from analyses.bayes_chimera.chimera_scorer import (
    canonical_path_transitions,
    filter_to_canonical,
    compute_canonical_fraction,
    fit_per_position_frequencies,
    fit_joint_patterns,
)

NY_ROOT = Path("/archive/users/pedro/ny")
BG_OUT = Path("/archive/users/pedro/ny/bayes_chimera_bg")
VALID_OUT = Path("/archive/users/pedro/ny/bayes_chimera_validation")

CASSETTE_TYPE = "5mer"
BULK_SAMPLES = ["4T1_11", "F7_1_FACS", "Fpp4"]
P_CHIMERA_MAX = 0.1
CANONICAL_FRAC_MIN = 0.999  # Effectively == 1.0; allow rounding tolerance.


def assembled_path(sample: str) -> Path:
    primary = NY_ROOT / sample / "intermediate" / "assembled_debug.parquet"
    if primary.exists():
        return primary
    return NY_ROOT / sample / "pre_intbc_20260419_intermediate" / "assembled_debug.parquet"


# %% [markdown]
# ## Compute canonical_fraction and merge with 04's UCHIME scores

# %%
combined_validated_consensus_parts: list[pl.DataFrame] = []

for sample in BULK_SAMPLES:
    p = assembled_path(sample)
    if not p.exists():
        print(f"[skip] {sample}: {p} not found")
        continue
    asm = filter_to_canonical(pl.scan_parquet(p), CASSETTE_TYPE)

    # Per-UMI canonical_fraction.
    cf = compute_canonical_fraction(asm, CASSETTE_TYPE).collect()
    print(f"[{sample}] canonical_fraction computed for {cf.height:,} UMIs")

    # Per-UMI UCHIME score from 04.
    score_path = VALID_OUT / f"{sample}__well_covered_scored.parquet"
    if score_path.exists():
        chim = pl.read_parquet(score_path).select(["sbc", "umi", "p_chimera"])
        per_umi = cf.join(chim, on=["sbc", "umi"], how="left").with_columns(
            pl.col("p_chimera").fill_null(1.0)  # No Stage 2 score = treat as suspect
        )
    else:
        print(f"[warn] {sample}: no 04 score file; treating all p_chimera = 1.0")
        per_umi = cf.with_columns(pl.lit(1.0).alias("p_chimera"))

    # Apply both gates.
    validated = per_umi.filter(
        (pl.col("p_chimera") < P_CHIMERA_MAX)
        & (pl.col("canonical_fraction") >= CANONICAL_FRAC_MIN)
    )
    n_total = per_umi.height
    n_pass = validated.height
    print(f"  {n_pass:,} of {n_total:,} UMIs validated ({100*n_pass/max(n_total,1):.1f}%)")

    # Pull the consensus rows for those validated UMIs (one row per UMI per transition).
    consensus = (
        asm.collect()
        .join(validated.select(["sbc", "umi"]), on=["sbc", "umi"], how="inner")
        .select(["sbc", "umi", "start_meta", "end_meta", "consensus_seq"])
    )
    combined_validated_consensus_parts.append(consensus)

combined_validated = pl.concat(combined_validated_consensus_parts, how="vertical_relaxed")
n_umis_validated = combined_validated.select(pl.struct(["sbc", "umi"]).n_unique()).item()
print(f"\nCombined validated bulk: {combined_validated.height:,} rows from {n_umis_validated:,} UMIs")

# %% [markdown]
# ## Refit per-position + joint patterns from the validated subset

# %%
transitions = canonical_path_transitions(CASSETTE_TYPE)

print("[fit] validated per-position")
validated_freqs = fit_per_position_frequencies(combined_validated)
print(f"  rows: {validated_freqs.height}")

print("[fit] validated joint patterns")
validated_joint = fit_joint_patterns(combined_validated, transitions, top_k=10000)
print(f"  patterns: {validated_joint.height}")

# %% [markdown]
# ## Compare to the unfiltered combined-bulk reference

# %%
unfiltered_freqs = pl.read_parquet(BG_OUT / "combined" / "per_position.parquet")
unfiltered_joint = pl.read_parquet(BG_OUT / "combined" / "joint_patterns.parquet")
print("\n=== Unfiltered vs validated reference ===")
print(f"per_position rows:  unfiltered = {unfiltered_freqs.height:,}, validated = {validated_freqs.height:,}")
print(f"joint pattern rows: unfiltered = {unfiltered_joint.height:,}, validated = {validated_joint.height:,}")

# %% [markdown]
# ## Persist the validated reference

# %%
out = BG_OUT / "validated"
out.mkdir(parents=True, exist_ok=True)
validated_freqs.write_parquet(out / "per_position.parquet")
validated_joint.write_parquet(out / "joint_patterns.parquet")
print(f"\nwrote {out}")

# %% [markdown]
# ## Top validated joint patterns (sanity check)

# %%
print("\n=== Top 10 validated joint patterns ===")
print(validated_joint.head(10))
