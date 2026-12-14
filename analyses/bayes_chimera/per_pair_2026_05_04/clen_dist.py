"""Look at the trimmed-cassette length distribution for short-contig UMIs
that fail Check B (length window). Are they too short (potentially real big deletions)
or too long (true chimeras)?
"""
import polars as pl
from pathlib import Path
import numpy as np

WD = Path("/home/gruengroup/pedro/projects/lt/workdir/20260202_pe/s3_3c")

START_ANCHOR = "GCAGCCGACTCCAGC"
END_ANCHOR = "CTGCTCACCTAT"
MIN_CASSETTE_LEN = 600
MAX_CASSETTE_LEN = 1200

# Short-contig UMIs
contigs = pl.read_ipc(WD / "contigs_segmented_filtered_valid.arrow", columns=["sbc", "umi", "length"])
short_umis = contigs.filter(pl.col("length") < 500).select(["sbc", "umi"]).lazy()
long_umis = contigs.filter(pl.col("length") >= 500).select(["sbc", "umi"]).lazy()

# For each read in short-contig UMIs, compute trimmed cassette length
print("Computing trimmed cassette length for short-contig UMIs ...", flush=True)

def get_clen_dist(umi_keys_lf, label):
    reads = (
        pl.scan_ipc(WD / "parsed_reads.arrow")
        .filter(pl.col("valid_umi") == True)
        .join(umi_keys_lf, on=["sbc", "umi"], how="inner")
        .select(["sbc", "umi", "r2_seq"])
        .with_columns(
            pl.col("r2_seq")
                .str.replace(f'^.*{START_ANCHOR}', START_ANCHOR)
                .str.replace(f'{END_ANCHOR}.*$', END_ANCHOR)
                .alias("_cassette")
        )
        .with_columns(
            (pl.col("_cassette").str.contains(START_ANCHOR, literal=True) &
             pl.col("_cassette").str.contains(END_ANCHOR, literal=True)).alias("has_both"),
            pl.col("_cassette").str.len_chars().alias("clen"),
        )
        .filter(pl.col("has_both"))
        .select(["sbc", "umi", "clen"])
        .collect()
    )
    print(f"\n=== {label}: {reads.height} reads with both anchors ===")
    c = reads["clen"].to_numpy()
    print(f"  trimmed cassette length: min={c.min()}, p1={np.percentile(c,1):.0f}, p5={np.percentile(c,5):.0f}, "
          f"p25={np.percentile(c,25):.0f}, median={np.median(c):.0f}, "
          f"p75={np.percentile(c,75):.0f}, p95={np.percentile(c,95):.0f}, p99={np.percentile(c,99):.0f}, max={c.max()}")
    print()
    bins = [0, 100, 200, 300, 400, 500, 600, 700, 800, 900, 1000, 1100, 1200, 1500, 2000, c.max()+1]
    print("  Cassette length histogram:")
    for lo, hi in zip(bins[:-1], bins[1:]):
        n = ((c >= lo) & (c < hi)).sum()
        if n > 0:
            bar = '#' * int(50 * n / len(c))
            in_window = " [PASS]" if (lo >= MIN_CASSETTE_LEN and hi <= MAX_CASSETTE_LEN+1) else ""
            print(f"    [{lo:>5d}, {hi:>5d}): {n:>8d} ({n/len(c)*100:5.1f}%){in_window}  {bar}")
    too_short = (c < MIN_CASSETTE_LEN).sum()
    too_long = (c > MAX_CASSETTE_LEN).sum()
    in_window = ((c >= MIN_CASSETTE_LEN) & (c <= MAX_CASSETTE_LEN)).sum()
    print(f"\n  too short (< 600):  {too_short:>8d} ({too_short/len(c)*100:5.1f}%)")
    print(f"  in window [600,1200]: {in_window:>6d} ({in_window/len(c)*100:5.1f}%)")
    print(f"  too long  (> 1200): {too_long:>8d} ({too_long/len(c)*100:5.1f}%)")
    return reads

# Per-UMI: max clen of reads in this UMI (the "best" candidate)
def per_umi_max_clen(reads):
    return reads.group_by(["sbc", "umi"]).agg(pl.col("clen").max().alias("max_clen"))

short_reads = get_clen_dist(short_umis, "SHORT-contig UMIs (contig < 500)")
long_reads = get_clen_dist(long_umis, "LONG-contig UMIs (contig >= 500) — sanity check")

# Per-UMI max clen
print("\n\n=== Per-UMI MAX trimmed cassette length (best read per UMI) ===")
for label, reads in [("SHORT-contig", short_reads), ("LONG-contig", long_reads)]:
    pm = per_umi_max_clen(reads)
    n_total = pm.height
    in_w = pm.filter((pl.col("max_clen") >= MIN_CASSETTE_LEN) & (pl.col("max_clen") <= MAX_CASSETTE_LEN)).height
    too_short = pm.filter(pl.col("max_clen") < MIN_CASSETTE_LEN).height
    too_long = pm.filter(pl.col("max_clen") > MAX_CASSETTE_LEN).height
    print(f"\n{label} ({n_total} UMIs with ≥1 read having both anchors):")
    print(f"  best read in window:  {in_w:>7d} ({in_w/n_total*100:5.1f}%)")
    print(f"  best read too short:  {too_short:>7d} ({too_short/n_total*100:5.1f}%)")
    print(f"  best read too long :  {too_long:>7d} ({too_long/n_total*100:5.1f}%)")
    pm_arr = pm["max_clen"].to_numpy()
    print(f"  max_clen distribution: median={np.median(pm_arr):.0f}, p25={np.percentile(pm_arr,25):.0f}, p75={np.percentile(pm_arr,75):.0f}")

# Sensitivity: if we relaxed MIN to 400 or 300, how many SHORT UMIs would we recover?
print("\n\n=== Recovery sensitivity (SHORT-contig UMIs only): ===")
short_pm = per_umi_max_clen(short_reads)
short_arr = short_pm["max_clen"].to_numpy()
print(f"  Total short-contig UMIs with ≥1 anchored read: {len(short_arr)}")
for thresh in [200, 300, 400, 500, 600]:
    in_w = ((short_arr >= thresh) & (short_arr <= MAX_CASSETTE_LEN)).sum()
    print(f"  If min_cassette_len lowered {MIN_CASSETTE_LEN} -> {thresh}: {in_w} UMIs would pass ({in_w/len(short_arr)*100:.1f}% of anchored short UMIs, +{in_w/78298*100:.1f}% of all 78,298 short UMIs)")
