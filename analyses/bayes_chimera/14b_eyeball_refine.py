# %% [markdown]
# # 14b — Eyeball the intBC reassignments
#
# Inspect what intbc_refine actually did per-UMI:
#   - Cross-tabulate original vs refined consistency status.
#   - Sample reassigned (cell, intBC) pairs: what was the original intBC, what
#     became the refined one, what does cell-line truth say?
#   - Profile UMIs that became unassignable.

# %%
from pathlib import Path
import polars as pl

NY_ROOT = Path("/archive/users/pedro/ny")
REFINED_OUT = NY_ROOT / "bayes_chimera_sc_per_intbc_refined"
VAL_OUT = NY_ROOT / "bayes_chimera_cellline_validation"

SAMPLE = "s3_3c"

# %% [markdown]
# ## Per-UMI refined assignment

# %%
refined = pl.read_parquet(REFINED_OUT / f"{SAMPLE}__refined_intbcs.parquet")
print(f"per-UMI refined: {refined.height:,} UMIs")
print(refined.head(3))

# %% [markdown]
# ## Cross-tabulate (cell, intbc_assigned) consistency vs (cell, intbc_refined) consistency

# %%
# Original consistency (per (cbc, intbc_assigned))
cons_orig = pl.read_parquet(VAL_OUT / f"{SAMPLE}__cellline_consistency.parquet")
cons_orig = cons_orig.select(["cbc", "intbc", pl.col("consistency_status").alias("orig_status")])

# Build per-UMI orig consistency by joining on (cbc, intbc_assigned).
per_umi = refined.with_columns(pl.col("intbc_assigned").alias("intbc")).join(
    cons_orig, on=["cbc", "intbc"], how="left"
).rename({"orig_status": "orig_consistency"}).drop("intbc")

# Build per-UMI refined consistency by joining on (cbc, intbc_refined).
# We need to compute consistency for refined (cbc, intbc_refined) pairs from scratch
# (they may not be in cons_orig because that file was for intbc_assigned pairs only).
#
# Cell-origin labels are per-cell; intbc-population labels are per-intbc.
# Reconstruct consistency for any (cbc, intbc) pair using the same logic.
cell_orig = pl.read_parquet(VAL_OUT / f"{SAMPLE}__cell_origin.parquet").select(
    ["cbc", "cell_origin"]
)
# intbc → population mapping (4T1 / F7 / shared / unknown)
ref = pl.read_parquet(NY_ROOT / "bayes_chimera_bg/validated_per_intbc/per_intbc_entries.parquet")

def classify_pop(libs):
    has_4t1 = "4T1_11" in libs
    has_f7 = "F7_1_FACS" in libs or "Fpp4" in libs
    if has_4t1 and has_f7:
        return "shared"
    if has_4t1:
        return "4T1"
    if has_f7:
        return "F7"
    return "unknown"

intbc_pop = (
    ref.group_by("intbc")
    .agg(pl.col("validating_libraries").list.explode().unique().alias("libs"))
    .with_columns(
        pl.col("libs").map_elements(classify_pop, return_dtype=pl.String).alias("population")
    )
    .select(["intbc", "population"])
)

def attach_consistency(df: pl.DataFrame, intbc_col: str, status_col: str) -> pl.DataFrame:
    # Bring cell origin and intbc population, then derive status per the same
    # rules as 10_cellline_validation.py.
    enriched = (
        df.join(cell_orig, on="cbc", how="left")
        .join(
            intbc_pop.rename({"intbc": intbc_col, "population": "_pop"}),
            on=intbc_col, how="left",
        )
        .with_columns(pl.col("_pop").fill_null("unknown"))
    )
    return enriched.with_columns(
        pl.when(pl.col("cell_origin") == "uninformative")
        .then(pl.lit("cell_uninformative"))
        .when(pl.col("cell_origin") == "mixed")
        .then(pl.lit("cell_mixed"))
        .when(pl.col("_pop") == "unknown")
        .then(pl.lit("intbc_unknown"))
        .when(pl.col("_pop") == "shared")
        .then(pl.lit("intbc_shared"))
        .when(pl.col("_pop") == pl.col("cell_origin"))
        .then(pl.lit("consistent"))
        .otherwise(pl.lit("INCONSISTENT_cross_population"))
        .alias(status_col)
    ).drop(["cell_origin", "_pop"])


# Drop unassignable for the refined-status comparison (refined=null → no pair).
df = refined.filter(pl.col("intbc_refined").is_not_null())
df_orig = attach_consistency(df, "intbc_assigned", "orig_status")
df_both = attach_consistency(df_orig, "intbc_refined", "refined_status")

print("\n=== Cross-tabulation: original vs refined consistency status (per UMI) ===")
print("(unassignable UMIs excluded — they get dropped by refine)\n")
ct = (
    df_both
    .group_by(["orig_status", "refined_status"])
    .agg(pl.len().alias("n_umis"))
    .pivot(on="refined_status", index="orig_status", values="n_umis", aggregate_function="first")
    .fill_null(0)
)
print(ct)

# %% [markdown]
# ## Sample reassigned UMIs by direction (where orig != refined)

# %%
reassigned = df_both.filter(pl.col("intbc_assigned") != pl.col("intbc_refined"))
print(f"\n=== Reassigned UMIs: {reassigned.height:,} ===\n")
print("status transitions:")
print(
    reassigned.group_by(["orig_status", "refined_status"])
    .agg(pl.len().alias("n"))
    .sort("n", descending=True)
    .head(10)
)

# %% [markdown]
# ## Where unassignable UMIs came from (which orig consistency category)

# %%
unassign = refined.filter(pl.col("intbc_refined").is_null())
print(f"\n=== Unassignable UMIs: {unassign.height:,} (no transitions matched the bulk reference) ===\n")
unassign_orig = attach_consistency(unassign, "intbc_assigned", "orig_status")
print("originally classified as:")
print(unassign_orig.group_by("orig_status").agg(pl.len().alias("n")).sort("n", descending=True))


# %% [markdown]
# ## Spot-check: a few concrete reassigned cases

# %%
print("\n=== 10 sample reassignments (orig != refined, n_supporting_refined high) ===")
print(
    reassigned
    .sort("n_transitions_supporting_refined", descending=True)
    .head(10)
    .select([
        pl.col("cbc").str.slice(0, 12).alias("cbc"),
        pl.col("umi").str.slice(0, 8).alias("umi"),
        pl.col("intbc_assigned").str.slice(0, 12).alias("orig_intbc"),
        pl.col("intbc_refined").str.slice(0, 12).alias("refined_intbc"),
        "n_transitions_observed",
        "n_transitions_supporting_refined",
        "refine_score",
        "orig_status",
        "refined_status",
    ])
)
