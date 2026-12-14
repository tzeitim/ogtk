"""Audit: of the 90 intBCs that bayes_chimera produced, why do only 17 reach the tree?
Check each downstream filter."""
import polars as pl
from pathlib import Path

WD = Path("/home/gruengroup/pedro/projects/lt/workdir/20260202_pe/s3_3c")

# 90 unique intBCs from bayes_chimera refine
refined = (
    pl.read_parquet(WD / "intermediate/intbc_assigned_refined.parquet")
    .filter(pl.col("intbc_refined").is_not_null())
)
intbcs_90 = refined["intbc_refined"].unique().to_list()
print(f"intBCs from bayes refine: {len(intbcs_90)}")

# After vmf >= 0.3 gate
scores = pl.read_parquet(WD / "bayes_chimera_scores.parquet")
intbcs_post_vmf = scores.filter(pl.col("validated_match_fraction") >= 0.3)["intbc"].unique().to_list()
print(f"intBCs after vmf >= 0.3: {len(intbcs_post_vmf)}")

# In intbc_whitelist
whitelist = pl.read_parquet("/home/gruengroup/pedro/projects/lt/conf/pe_whitelist.parquet")
print(f"intBCs in whitelist: {whitelist.height}")
print(f"whitelist columns: {whitelist.columns}")
print(whitelist.head())

# How many of the bayes 90 are in the whitelist?
wl_intbcs = set(whitelist["intBC"].to_list())
bayes_in_wl = [i for i in intbcs_90 if i in wl_intbcs]
print(f"\nbayes-90 ∩ whitelist: {len(bayes_in_wl)}")
bayes_not_wl = [i for i in intbcs_90 if i not in wl_intbcs]
print(f"bayes-90 NOT in whitelist: {len(bayes_not_wl)}")
if bayes_not_wl:
    print(f"  examples: {bayes_not_wl[:10]}")

# How many UMIs do the bayes-not-whitelist intBCs represent?
n_lost = refined.filter(pl.col("intbc_refined").is_in(bayes_not_wl)).height
n_kept = refined.filter(pl.col("intbc_refined").is_in(bayes_in_wl)).height
print(f"  UMIs in bayes-not-whitelist intBCs: {n_lost}")
print(f"  UMIs in bayes-AND-whitelist intBCs: {n_kept}")

# In the tree (alleles_pl_collapsed_span_unedited)
collapsed = pl.read_parquet(WD / "v1_results/alleles_pl_collapsed_span_unedited.parquet")
intbcs_in_tree = collapsed["intBC"].unique().to_list()
print(f"\nintBCs in v1 tree input: {len(intbcs_in_tree)}")

# Diff
in_tree_set = set(intbcs_in_tree)
in_wl_intbcs_in_bayes = [i for i in bayes_in_wl if i not in in_tree_set]
print(f"intBCs in bayes ∩ whitelist but NOT in tree: {len(in_wl_intbcs_in_bayes)}")
if in_wl_intbcs_in_bayes:
    print(f"  examples: {in_wl_intbcs_in_bayes[:10]}")

# How many UMIs/cells do these "lost in alignment/filter" intBCs have?
n_lost2 = refined.filter(pl.col("intbc_refined").is_in(in_wl_intbcs_in_bayes)).height
print(f"  UMIs in these 'lost-after-whitelist' intBCs: {n_lost2}")

# Per-intbc cell count and UMI count for the bayes-90
print("\nBayes-90 intBC stats (UMIs and cells per intBC):")
per_intbc = refined.group_by("intbc_refined").agg(
    pl.col("umi").n_unique().alias("n_umis"),
    pl.col("cbc").n_unique().alias("n_cells"),
).sort("n_umis", descending=True)
print(f"  in whitelist & in tree:")
in_both = per_intbc.filter(pl.col("intbc_refined").is_in(in_tree_set))
print(in_both.head(20))
print(f"\n  in whitelist but NOT in tree:")
not_in_tree = per_intbc.filter(pl.col("intbc_refined").is_in(set(in_wl_intbcs_in_bayes)))
print(not_in_tree.head(20))
print(f"\n  NOT in whitelist:")
not_in_wl_stats = per_intbc.filter(pl.col("intbc_refined").is_in(set(bayes_not_wl)))
print(not_in_wl_stats.head(20))
