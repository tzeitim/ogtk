"""For each UMI in chimera_filter output, compare contig length to raw read material.

Question: Among UMIs whose final contig is < 500 bp, do they HAVE long reads (so stitch
is the bug) or are their reads also short (depth-limited biology)?
"""
import polars as pl
from pathlib import Path
import numpy as np

WD = Path("/home/gruengroup/pedro/projects/lt/workdir/20260202_pe/s3_3c")

# 1. Per-UMI contig length from chimera_filter output
contigs = pl.read_ipc(WD / "contigs_segmented_filtered_valid.arrow", columns=["sbc", "umi", "length", "reads"])
print(f"chimera_filter UMIs: {contigs.height}")
print(f"  contig length: median={int(contigs['length'].median())}, p25={int(contigs['length'].quantile(0.25))}, p75={int(contigs['length'].quantile(0.75))}, max={int(contigs['length'].max())}")
print(f"  frac >= 500 bp: {(contigs['length'] >= 500).mean():.3f}")
print(f"  frac >= 800 bp: {(contigs['length'] >= 800).mean():.3f}")
print()

# 2. Per-UMI read stats from parsed_reads (filtered to chimera_filter survivors)
print("Computing per-UMI read stats from parsed_reads.arrow ...", flush=True)
per_umi = (
    pl.scan_ipc(WD / "parsed_reads.arrow")
    .filter(pl.col("valid_umi") == True)
    .select([
        pl.col("sbc"),
        pl.col("umi"),
        pl.col("r2_seq").str.len_chars().alias("read_len"),
    ])
    .group_by(["sbc", "umi"])
    .agg([
        pl.len().alias("n_reads_raw"),
        pl.col("read_len").max().alias("max_read_len"),
        pl.col("read_len").sum().alias("total_read_len"),
        pl.col("read_len").mean().alias("mean_read_len"),
        pl.col("read_len").median().alias("median_read_len"),
    ])
    .collect()
)
print(f"per_umi raw read stats: {per_umi.height} UMIs")
print()

# 3. Join (only UMIs that survived chimera_filter and have raw reads)
joined = contigs.join(per_umi, on=["sbc", "umi"], how="inner")
print(f"joined: {joined.height} UMIs (chimera survivors with read stats)")
print(f"  unmatched in contigs: {contigs.height - joined.height}")
print()

# Per-UMI category by contig length
joined = joined.with_columns(
    pl.when(pl.col("length") >= 500).then(pl.lit("LONG (contig>=500)"))
    .otherwise(pl.lit("SHORT (contig<500)"))
    .alias("category")
)

# 4. Compare read material between short-contig and long-contig UMIs
print("=" * 100)
print(f"{'CATEGORY':25s} {'n_umis':>8s} {'reads/umi':>10s} {'max_read':>10s} {'mean_read':>10s} {'total_read':>11s} {'contig_len':>11s}")
print("-" * 100)
for cat, sub in [("LONG (contig>=500)", joined.filter(pl.col("length") >= 500)),
                  ("SHORT (contig<500)", joined.filter(pl.col("length") < 500))]:
    n = sub.height
    print(f"{cat:25s} {n:>8d} "
          f"{int(sub['n_reads_raw'].median()):>4d}({int(sub['n_reads_raw'].quantile(0.75)):>3d})  "
          f"{int(sub['max_read_len'].median()):>4d}({int(sub['max_read_len'].quantile(0.75)):>3d})  "
          f"{int(sub['mean_read_len'].median()):>4d}({int(sub['mean_read_len'].quantile(0.75)):>3d})  "
          f"{int(sub['total_read_len'].median()):>5d}({int(sub['total_read_len'].quantile(0.75)):>4d})  "
          f"{int(sub['length'].median()):>5d}({int(sub['length'].quantile(0.75)):>4d})")
print("=" * 100)
print("(values shown as median(p75))")
print()

# 5. The key diagnostic: among SHORT-contig UMIs, do they have long reads?
short = joined.filter(pl.col("length") < 500)
n = short.height
print(f"\nKey diagnostic: among {n} SHORT-contig UMIs (contig < 500 bp):")
for thresh in [400, 500, 600, 800, 1000]:
    has_long_read = (short["max_read_len"] >= thresh).sum()
    print(f"  max_read_len >= {thresh} bp: {has_long_read:>7d} ({has_long_read/n*100:5.1f}%) — these should have produced contig >= {thresh}")

print()
print("Among SHORT-contig UMIs with at least one read >= 600 bp:")
recoverable = short.filter(pl.col("max_read_len") >= 600)
print(f"  count: {recoverable.height} ({recoverable.height/n*100:.1f}% of short UMIs)")
print(f"  contig length: median={int(recoverable['length'].median())}, p75={int(recoverable['length'].quantile(0.75))}")
print(f"  max read length: median={int(recoverable['max_read_len'].median())}, p75={int(recoverable['max_read_len'].quantile(0.75))}")
print(f"  n_reads: median={int(recoverable['n_reads_raw'].median())}, p75={int(recoverable['n_reads_raw'].quantile(0.75))}")
print(f"  total_read_len: median={int(recoverable['total_read_len'].median())}")
print()
print(f"  >>> If we had picked the longest read instead of stitching, contig would be ~{int(recoverable['max_read_len'].median())} bp")
print(f"  >>> instead of the actual {int(recoverable['length'].median())} bp")

# 6. Cross-reference with longest-read vs stitch path (if we can infer)
print()
print("Distribution of UMIs by (max_read_len bin) x (contig_len bin):")
joined_b = joined.with_columns([
    pl.when(pl.col("max_read_len") >= 800).then(pl.lit("read>=800"))
    .when(pl.col("max_read_len") >= 600).then(pl.lit("read 600-800"))
    .when(pl.col("max_read_len") >= 400).then(pl.lit("read 400-600"))
    .otherwise(pl.lit("read<400")).alias("read_bin"),
    pl.when(pl.col("length") >= 800).then(pl.lit("contig>=800"))
    .when(pl.col("length") >= 500).then(pl.lit("contig 500-800"))
    .when(pl.col("length") >= 300).then(pl.lit("contig 300-500"))
    .otherwise(pl.lit("contig<300")).alias("contig_bin"),
])
xtab = joined_b.group_by(["read_bin", "contig_bin"]).agg(pl.len().alias("n")).sort(["read_bin", "contig_bin"])
pivoted = xtab.pivot(on="contig_bin", index="read_bin", values="n").fill_null(0)
# Sort columns
col_order = ["read_bin", "contig<300", "contig 300-500", "contig 500-800", "contig>=800"]
existing = [c for c in col_order if c in pivoted.columns]
pivoted = pivoted.select(existing)
print(pivoted)

# 7. What about UMIs with bayes_chimera score data — are short-contig ones systematically vmf < 0.3?
print()
print("Cross-checking: do SHORT-contig UMIs correlate with vmf scores?")
# bayes_chimera_scores is per (cbc, intbc) not per UMI, so we need to join
# For now, just confirm that short-contig UMIs aren't being chimera-flagged at the pair level
# (since they survived chimera_filter, they shouldn't be — but let's see)
