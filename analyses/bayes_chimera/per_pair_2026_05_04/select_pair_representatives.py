"""Per-(cell, intBC) representative read selection.

For each (cell, intBC) pair surviving the bayes_chimera vmf gate, picks the
longest read across all UMIs that passes structural validity checks (anchors,
length window, intBC consistency, META consistency). Skips Check 3 (per-segment
agreement) which is a per-UMI concept that doesn't translate cleanly to the
pair level.

Output schema matches `contigs_segmented_filtered_valid.{arrow|parquet}` so it
can drop into the existing plug_cassiopeia + build_trees flow:
    [sbc, umi, contig, length, sample_id, reads]

The compound `umi` is constructed as `cbc + intbc_refined`, so plug_cassiopeia's
slice(0, 16) gives the cell barcode and slice(16) gives the integration barcode
as the per-pair "UMI" identifier.
"""
import polars as pl
from pathlib import Path
import sys

sys.path.insert(0, '/home/gruengroup/pedro/src/ogtk')
from ogtk.ltr.fracture.pipeline.segmentation import select_longest_valid_read_per_umi

WD = Path("/home/gruengroup/pedro/projects/lt/workdir/20260202_pe/s3_3c")
METAS_CSV = "/home/gruengroup/pedro/src/ogtk/ogtk/ltr/fracture/extensions/PEtracer_metas_flanks.csv"
SAMPLE_ID = "s3_3c"

START_ANCHOR = "GCAGCCGACTCCAGC"
END_ANCHOR = "CTGCTCACCTAT"
MIN_CASSETTE_LEN = 600
MAX_CASSETTE_LEN = 1200
MIN_METAS_PRESENT = 1
VMF_THRESHOLD = 0.3

# 1. Universe: pairs surviving vmf gate
metas = pl.read_csv(METAS_CSV)
scores = pl.read_parquet(WD / "bayes_chimera_scores.parquet")
surviving_pairs = (
    scores
    .filter(pl.col("validated_match_fraction") >= VMF_THRESHOLD)
    .select(["cbc", "intbc"])
)
print(f"Surviving (cell, intBC) pairs after vmf >= {VMF_THRESHOLD}: {surviving_pairs.height}", flush=True)

# 2. Refined intBC per (cbc, umi), filtered to surviving pairs
refined = (
    pl.read_parquet(WD / "intermediate/intbc_assigned_refined.parquet")
    .filter(pl.col("intbc_refined").is_not_null())
    .select(["cbc", "umi", "intbc_refined"])
    .join(surviving_pairs.rename({"intbc": "intbc_refined"}), on=["cbc", "intbc_refined"], how="inner")
)
print(f"UMIs in surviving pairs: {refined.height}", flush=True)

# 3. Build read-level LazyFrame: for each read, attach (cbc, intbc_refined) of its UMI
reads_ldf = (
    pl.scan_ipc(WD / "parsed_reads.arrow")
    .filter(pl.col("valid_umi") == True)
    .join(refined.lazy(), on=["cbc", "umi"], how="inner")
    .select(["sbc", "umi", "cbc", "intbc_refined", "intbc", "r2_seq", "reads_intbc"])
)

# 4. Pick longest valid read per (cbc, intbc_refined) using the existing function
print("Picking longest valid read per pair ...", flush=True)
best = select_longest_valid_read_per_umi(
    reads_ldf=reads_ldf,
    metas=metas,
    cassette_start_anchor=START_ANCHOR,
    cassette_end_anchor=END_ANCHOR,
    group_cols=['cbc', 'intbc_refined'],
    intbc_col='intbc',
    intbc_refined_col='intbc_refined',
    seq_col='r2_seq',
    min_cassette_len=MIN_CASSETTE_LEN,
    max_cassette_len=MAX_CASSETTE_LEN,
    min_metas_present=MIN_METAS_PRESENT,
    assembled_segments_df=None,  # skip Check 3 (per-UMI segment agreement)
    logger=None,
)
print(f"Pairs with a valid representative read: {best.height}", flush=True)
print(best.head())
print()

# 5. Compute per-pair total read count (sum across UMIs)
print("Computing per-pair total read count ...", flush=True)
pair_reads = (
    pl.scan_ipc(WD / "parsed_reads.arrow")
    .filter(pl.col("valid_umi") == True)
    .select(["cbc", "umi", "reads_intbc"])
    .unique(subset=["cbc", "umi"], keep="first")
    .join(refined.lazy().select(["cbc", "umi", "intbc_refined"]), on=["cbc", "umi"], how="inner")
    .group_by(["cbc", "intbc_refined"])
    .agg(pl.col("reads_intbc").sum().cast(pl.UInt32).alias("reads"))
    .collect()
)

# 6. Format output to match contigs_segmented_filtered_valid schema
output = (
    best
    .join(pair_reads, on=["cbc", "intbc_refined"], how="left")
    .with_columns([
        pl.lit("").alias("sbc"),
        (pl.col("cbc") + pl.col("intbc_refined")).alias("umi"),
        pl.lit(SAMPLE_ID).alias("sample_id"),
    ])
    .select(["sbc", "umi", "contig", "length", "sample_id", "reads"])
)
print(f"\nOutput rows: {output.height}")
print(output.head())

# 7. Verify uniqueness
n_unique_umis = output["umi"].n_unique()
print(f"Unique compound UMIs: {n_unique_umis} (should equal row count: {output.height})")
assert n_unique_umis == output.height, "Compound UMI is not unique per row — bug in construction"

# 8. Save
out_path = WD / "contigs_segmented_filtered_valid_per_pair.arrow"
output.write_ipc(out_path)
print(f"\nSaved to {out_path}")

# 9. Quick stats
import numpy as np
arr = output["length"].to_numpy()
print(f"\nContig length: median={np.median(arr):.0f}, p25={np.percentile(arr,25):.0f}, p75={np.percentile(arr,75):.0f}, max={arr.max()}")
print(f"Frac >= 500: {(arr >= 500).mean():.3f}")
print(f"Frac >= 800: {(arr >= 800).mean():.3f}")

# Per-cell intBC count
per_cell = output.with_columns(pl.col("umi").str.slice(0, 16).alias("cbc")).group_by("cbc").agg(pl.len().alias("n_intbc"))
arr2 = per_cell["n_intbc"].to_numpy()
print(f"\nCells with ≥1 representative: {len(arr2)}")
print(f"intBCs per cell: median={int(np.median(arr2))}, p75={int(np.percentile(arr2,75))}, p90={int(np.percentile(arr2,90))}, p95={int(np.percentile(arr2,95))}, max={int(arr2.max())}")
print(f"Cells with ≥2: {(arr2 >= 2).sum()} ({(arr2 >= 2).mean()*100:.1f}%)")
print(f"Cells with ≥3: {(arr2 >= 3).sum()} ({(arr2 >= 3).mean()*100:.1f}%)")
