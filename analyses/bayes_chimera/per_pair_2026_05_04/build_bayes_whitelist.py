"""Build an expanded intBC whitelist using the bayes-validated intBC set.

Replaces the current 24-entry pe_whitelist.parquet with a 90-entry version
containing every intBC the bayes_chimera step matched against the bulk reference.
"""
import polars as pl
from pathlib import Path

WD = Path("/home/gruengroup/pedro/projects/lt/workdir/20260202_pe/s3_3c")

# Get all bayes-validated intBCs (with non-null intbc_refined)
refined = pl.read_parquet(WD / "intermediate/intbc_assigned_refined.parquet")
bayes_intbcs = refined.filter(pl.col("intbc_refined").is_not_null())["intbc_refined"].unique().to_list()
print(f"Bayes-validated intBCs: {len(bayes_intbcs)}")

# Get UMI counts per intBC for the 'len' field
per_intbc = (
    refined.filter(pl.col("intbc_refined").is_not_null())
    .group_by("intbc_refined")
    .agg(pl.len().alias("len"))
    .sort("len", descending=True)
    .rename({"intbc_refined": "intBC"})
)
print(per_intbc.head(10))

# Save to new whitelist file
out_path = "/home/gruengroup/pedro/projects/lt/conf/pe_whitelist_bayes90.parquet"
per_intbc.write_parquet(out_path)
print(f"\nSaved {per_intbc.height} intBCs to {out_path}")

# Show what's added vs original
orig_wl = pl.read_parquet("/home/gruengroup/pedro/projects/lt/conf/pe_whitelist.parquet")
orig_set = set(orig_wl["intBC"].to_list())
new_set = set(per_intbc["intBC"].to_list())
added = new_set - orig_set
removed = orig_set - new_set
print(f"\nAdded vs old whitelist: {len(added)} intBCs")
print(f"Removed vs old whitelist: {len(removed)} intBCs (old whitelist had {len(orig_set)} not in bayes)")
if removed:
    print(f"  Removed examples: {sorted(removed)[:5]}")
