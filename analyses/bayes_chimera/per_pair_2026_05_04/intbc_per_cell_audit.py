"""Audit: is "median 1 intBC per cell" biology, or is the pipeline losing intBCs?

Strategy: for cellBCs with high UMI count (= real cells, not noise), look at the
RAW per-read intBC distribution and track through pipeline stages.
"""
import polars as pl
from pathlib import Path
import numpy as np

WD = Path("/home/gruengroup/pedro/projects/lt/workdir/20260202_pe/s3_3c")

# 1. Per-cell UMI count and raw intBC count from parsed_reads
print("Loading parsed_reads ...", flush=True)
ldf = pl.scan_ipc(WD / "parsed_reads.arrow").filter(pl.col("valid_umi") == True)

# Per-cell stats
print("Per-cell stats from parsed_reads ...", flush=True)
per_cell_raw = (
    ldf
    .filter(pl.col("intbc").is_not_null())
    .select(["cbc", "umi", "intbc", "intbc_assigned", "intbc_valid_read"])
    .unique(subset=["cbc", "umi", "intbc"])
    .group_by("cbc")
    .agg(
        pl.col("umi").n_unique().alias("n_umis"),
        pl.col("intbc").n_unique().alias("n_intbc_raw"),
    )
    .collect()
)
print(f"Total cells with ≥1 valid_umi+intbc: {per_cell_raw.height}", flush=True)

# Distribution of UMIs per cell
n_umis = per_cell_raw["n_umis"].to_numpy()
print(f"\nUMIs per cell distribution:")
print(f"  median={int(np.median(n_umis))}, p75={int(np.percentile(n_umis,75))}, "
      f"p90={int(np.percentile(n_umis,90))}, p95={int(np.percentile(n_umis,95))}, "
      f"p99={int(np.percentile(n_umis,99))}, max={int(n_umis.max())}")

# Stratify by UMI count buckets
print(f"\nFor each UMI-count tier, the raw n_intbc/cell distribution:")
print(f"{'tier (n_umis)':>20s} {'cells':>8s} {'med_intbc':>10s} {'p75':>4s} {'p90':>4s} {'p95':>4s} {'max':>5s}")
print("-" * 80)
for lo, hi in [(1, 2), (2, 5), (5, 10), (10, 20), (20, 50), (50, 100), (100, 1_000_000)]:
    sub = per_cell_raw.filter((pl.col("n_umis") >= lo) & (pl.col("n_umis") < hi))
    if sub.height == 0:
        continue
    arr = sub["n_intbc_raw"].to_numpy()
    print(f"{f'[{lo}, {hi})':>20s} {sub.height:>8d} {int(np.median(arr)):>10d} {int(np.percentile(arr,75)):>4d} "
          f"{int(np.percentile(arr,90)):>4d} {int(np.percentile(arr,95)):>4d} {int(arr.max()):>5d}")

# Now do the same with intbc_assigned (per-UMI dominant after intbc_filter)
print("\n\nWith intbc_assigned (per-UMI dominant intbc, after intbc_filter):")
print(f"{'tier (n_umis)':>20s} {'cells':>8s} {'med_intbc':>10s} {'p75':>4s} {'p90':>4s} {'p95':>4s} {'max':>5s}")
print("-" * 80)
per_cell_assigned = (
    ldf
    .filter(pl.col("intbc_valid_read") == True)
    .select(["cbc", "umi", "intbc_assigned"])
    .unique(subset=["cbc", "umi"])
    .group_by("cbc")
    .agg(
        pl.col("umi").n_unique().alias("n_umis"),
        pl.col("intbc_assigned").n_unique().alias("n_intbc"),
    )
    .collect()
)
for lo, hi in [(1, 2), (2, 5), (5, 10), (10, 20), (20, 50), (50, 100), (100, 1_000_000)]:
    sub = per_cell_assigned.filter((pl.col("n_umis") >= lo) & (pl.col("n_umis") < hi))
    if sub.height == 0:
        continue
    arr = sub["n_intbc"].to_numpy()
    print(f"{f'[{lo}, {hi})':>20s} {sub.height:>8d} {int(np.median(arr)):>10d} {int(np.percentile(arr,75)):>4d} "
          f"{int(np.percentile(arr,90)):>4d} {int(np.percentile(arr,95)):>4d} {int(arr.max()):>5d}")

# After bayes_chimera refine + vmf gate
print("\n\nAfter bayes_chimera refine + vmf >= 0.3:")
scores = pl.read_parquet(WD / "bayes_chimera_scores.parquet")
surv = scores.filter(pl.col("validated_match_fraction") >= 0.3)
per_cell_bayes = surv.group_by("cbc").agg(pl.col("intbc").n_unique().alias("n_intbc"))
# Cross-tab with UMI count
joined = per_cell_bayes.join(per_cell_assigned.select(["cbc", "n_umis"]), on="cbc", how="left")
print(f"{'tier (n_umis)':>20s} {'cells':>8s} {'med_intbc':>10s} {'p75':>4s} {'p90':>4s} {'p95':>4s} {'max':>5s}")
print("-" * 80)
for lo, hi in [(1, 2), (2, 5), (5, 10), (10, 20), (20, 50), (50, 100), (100, 1_000_000)]:
    sub = joined.filter((pl.col("n_umis") >= lo) & (pl.col("n_umis") < hi))
    if sub.height == 0:
        continue
    arr = sub["n_intbc"].to_numpy()
    print(f"{f'[{lo}, {hi})':>20s} {sub.height:>8d} {int(np.median(arr)):>10d} {int(np.percentile(arr,75)):>4d} "
          f"{int(np.percentile(arr,90)):>4d} {int(np.percentile(arr,95)):>4d} {int(arr.max()):>5d}")

# Look at top 10 cells by UMI count and their raw vs assigned intbc count
print("\n\nTop 10 cells by UMI count — RAW intBC distribution per cell:")
top = per_cell_raw.sort("n_umis", descending=True).head(10)
print(top)
print("\nFor those top cells, what does intbc_assigned give?")
top_cells = top["cbc"].to_list()
top_assigned = per_cell_assigned.filter(pl.col("cbc").is_in(top_cells))
print(top_assigned.sort("n_umis", descending=True))

# Total unique intbcs in raw vs after refine
total_raw_intbc = ldf.select(pl.col("intbc").n_unique()).collect().item()
total_assigned_intbc = ldf.filter(pl.col("intbc_valid_read") == True).select(pl.col("intbc_assigned").n_unique()).collect().item()
total_refined_intbc = pl.read_parquet(WD / "intermediate/intbc_assigned_refined.parquet").filter(pl.col("intbc_refined").is_not_null())["intbc_refined"].n_unique()
print(f"\nTotal unique intBCs across whole sample:")
print(f"  raw observed: {total_raw_intbc}")
print(f"  intbc_assigned (post-filter): {total_assigned_intbc}")
print(f"  intbc_refined (bayes): {total_refined_intbc}")
print(f"  in tree (final, from earlier session): 17")
