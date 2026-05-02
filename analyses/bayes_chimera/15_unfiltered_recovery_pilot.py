# %% [markdown]
# # 15 — Unfiltered-flow pilot: recovering the 60% drop
#
# The current pipeline drops ~29% of s3_3c's UMIs because their reads
# disagree about intBC at the per-read level (intbc_dominant_fraction < 0.6).
# This pilot tests whether intbc_assign can recover useful information from
# those UMIs — by assembling them WITHOUT the filter and seeing what the
# sequence-evidence-based assignment decides.
#
# Approach (non-destructive):
#   1. Take a subsample of the dropped-but-recoverable UMIs (≥3 reads,
#      dom_frac ≥ 0.3).
#   2. Call assemble_segmented directly via polars to assemble them.
#   3. Run intbc_assign on the assembled output.
#   4. Report: how many recovered UMIs get a confident assignment, and what
#      cell-line truth label they end up with.

# %%
from pathlib import Path
import polars as pl

import ogtk.ltr.fracture.pipeline.api_ext  # noqa: F401  (side-effect: registers pl.LazyFrame.pp namespace)

from analyses.bayes_chimera.intbc_refine import refine_intbc_per_umi

NY_ROOT = Path("/archive/users/pedro/ny")
PILOT_OUT = NY_ROOT / "bayes_chimera_unfiltered_pilot"
PILOT_OUT.mkdir(parents=True, exist_ok=True)

SAMPLE = "s3_3c"
SAMPLE_DIR = NY_ROOT / SAMPLE
METAS_CSV = "/home/gruengroup/pedro/src/ogtk/ogtk/ltr/fracture/extensions/PEtracer_metas_flanks.csv"

# Anchors come from the xp template; for the SC pipeline these are the same as bulks.
START_ANCHOR = "GCAGCCGACTCCAGC"
END_ANCHOR = "CTGCTCACCTAT"

# %% [markdown]
# ## Identify recoverable UMIs (currently dropped by 60% filter)

# %%
pr = pl.scan_ipc(SAMPLE_DIR / "parsed_reads.arrow")

# UMIs the current filter DROPS but that have decent coverage:
#  - intbc_dominant_fraction < 0.6 (so intbc_valid_read = False for all reads)
#  - >= 3 reads in the UMI
#  - dom_frac >= 0.3 (some non-trivial intBC majority exists)
per_umi = (
    pr.group_by(["sbc","umi"])
    .agg(
        pl.col("intbc_dominant_fraction").first().alias("dom_frac"),
        pl.len().alias("n_reads"),
        pl.col("intbc_assigned").first().alias("ia"),
    )
    .filter(
        pl.col("dom_frac") < 0.6,
        pl.col("dom_frac") >= 0.3,
        pl.col("n_reads") >= 3,
    )
    .collect()
)
print(f"recoverable UMIs (dom_frac in [0.3, 0.6), n_reads>=3): {per_umi.height:,}")

# Subsample for the pilot.
SAMPLE_N = 20_000
recoverable_keys = per_umi.sample(n=min(SAMPLE_N, per_umi.height), seed=42).select(["sbc","umi"])
print(f"sampling {recoverable_keys.height:,} for the pilot")

# Pull the corresponding reads.
reads_pilot = pr.join(recoverable_keys.lazy(), on=["sbc","umi"], how="inner").collect()
print(f"pilot reads: {reads_pilot.height:,}")

# Override intbc_valid_read = True so the assembly machinery sees them all
# (we want to bypass the filter entirely).
reads_pilot = reads_pilot.with_columns(pl.lit(True).alias("intbc_valid_read"))

# %% [markdown]
# ## Assemble the recovered UMIs

# %%
metas = pl.read_csv(METAS_CSV)
print(f"loaded metas: {metas.height} rows")

debug_path = PILOT_OUT / "assembled_debug_recovered.parquet"
print(f"[assemble] running assemble_segmented on recovered UMIs → {debug_path}")
contigs_ldf = (
    reads_pilot.lazy()
    .pp.assemble_segmented(  # type: ignore[attr-defined]
        metas=metas,
        cassette_start_anchor=START_ANCHOR,
        cassette_end_anchor=END_ANCHOR,
        k=36,                       # match s3_3c YAML start_k
        min_coverage=2,             # match s3_3c YAML start_min_coverage
        debug_path=str(debug_path),
        method="shortest_path",
    )
)
contigs = contigs_ldf.collect()
print(f"  produced {contigs.height:,} contig rows from recovered UMIs")
print(f"  assembled_debug at {debug_path}")

# %% [markdown]
# ## Run intbc_assign on the recovered, unfiltered assembly

# %%
ref = pl.read_parquet(NY_ROOT / "bayes_chimera_bg/validated_per_intbc/per_intbc_entries.parquet")
print(f"loaded reference: {ref.height:,} entries × {ref['intbc'].n_unique():,} intBCs")

asm_recovered = pl.scan_parquet(debug_path)

refined = refine_intbc_per_umi(
    parsed_reads_ldf=pl.from_pandas(reads_pilot.to_pandas()).lazy(),
    assembled_ldf=asm_recovered,
    bulk_reference_df=ref,
    cassette_type="5mer",
    intbc_col="intbc_assigned",
)
print(f"\nrefine results on {refined.height:,} recovered UMIs:")
print(f"  with intbc_refined != null:  {refined.filter(pl.col('intbc_refined').is_not_null()).height:,}")
print(f"  unassignable (refined=null): {refined.filter(pl.col('intbc_refined').is_null()).height:,}")

print("\ndistribution of refine_score:")
print(refined.select("refine_score").describe())

# %% [markdown]
# ## How many recovered UMIs match a known intBC at ≥1 transition?

# %%
recovered_ok = refined.filter(pl.col("intbc_refined").is_not_null())
print(f"\nrecovered UMIs that DO match the bulk catalog: {recovered_ok.height:,}")
print(f"  → recovery yield: {100*recovered_ok.height / refined.height:.1f}% of the sample")
print(f"  → if scaled to all 470k recoverable UMIs: ~{int(recovered_ok.height/refined.height * 470000):,} UMIs recovered")

# Save outputs for inspection
refined.write_parquet(PILOT_OUT / f"{SAMPLE}__recovered_refined.parquet")
print(f"\nwrote refined outputs to {PILOT_OUT}")
