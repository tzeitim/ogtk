"""v3: per-(cell, intBC) consensus from all per-UMI contigs of the pair.

Initial design used de Bruijn assembly (rogtk shortest_path) but on the s3_3c
data the shortest-path traversal cuts through the cassette via shared flanking
sequence, returning ~232 bp contigs even when inputs are 600+ bp. We pivot to a
simple per-position majority-vote consensus across UMI contigs aligned at the
start_anchor. Single-UMI pairs pass through unchanged.
"""
import polars as pl
from pathlib import Path
import sys
import numpy as np

WD = Path("/home/gruengroup/pedro/projects/lt/workdir/20260202_pe/s3_3c")
SAMPLE_ID = "s3_3c"
CBC_LEN = 16
VMF_THRESHOLD = 0.3

CHAR_MAP = {'A': 0, 'C': 1, 'G': 2, 'T': 3}
REV_MAP = np.array(['A', 'C', 'G', 'T', 'N'])


def consensus(contigs: list[str]) -> str:
    """Per-position majority vote across contigs aligned at position 0.
    Positions where a contig has no data (because it's shorter) are simply
    excluded from that position's vote.
    """
    if not contigs:
        return ""
    if len(contigs) == 1:
        return contigs[0]
    max_len = max(len(c) for c in contigs)
    # char_matrix[i,j] ∈ {0..3} for ACGT, 4 for "no data" (or N)
    mat = np.full((len(contigs), max_len), 4, dtype=np.int8)
    for i, c in enumerate(contigs):
        for j, ch in enumerate(c):
            mat[i, j] = CHAR_MAP.get(ch, 4)
    out = np.empty(max_len, dtype=np.int8)
    for pos in range(max_len):
        col = mat[:, pos]
        valid = col[col < 4]
        if valid.size == 0:
            out[pos] = 4
        else:
            counts = np.bincount(valid, minlength=4)
            out[pos] = counts.argmax()
    return ''.join(REV_MAP[out].tolist())


# 1. Per-UMI contigs (chimera_filter survivors) — from backup since current
# workdir contigs may be a per-pair version from v1/v2.
contigs = pl.read_ipc(WD / "backup_per_umi" / "contigs_segmented_filtered_valid.arrow")
contigs = contigs.with_columns(pl.col("umi").str.slice(0, CBC_LEN).alias("cbc"))
print(f"Per-UMI contigs: {contigs.height}", flush=True)

# 2. Refined intBC
refined = (
    pl.read_parquet(WD / "intermediate/intbc_assigned_refined.parquet")
    .filter(pl.col("intbc_refined").is_not_null())
    .select(["umi", "intbc_refined"])
)
contigs = contigs.join(refined, on="umi", how="inner")

# 3. vmf gate
scores = pl.read_parquet(WD / "bayes_chimera_scores.parquet")
surviving = (
    scores
    .filter(pl.col("validated_match_fraction") >= VMF_THRESHOLD)
    .select(["cbc", "intbc"])
    .rename({"intbc": "intbc_refined"})
)
contigs = contigs.join(surviving, on=["cbc", "intbc_refined"], how="inner")
n_pairs = contigs.select(["cbc", "intbc_refined"]).unique().height
print(f"After vmf gate: {contigs.height} per-UMI contigs in {n_pairs} pairs", flush=True)

# 4. For each (cell, intBC) group, build consensus
print("Computing per-pair consensus ...", flush=True)
grouped = (
    contigs.group_by(["cbc", "intbc_refined"])
    .agg(
        pl.col("contig").alias("contigs_list"),
        pl.col("reads").sum().alias("reads_total"),
        pl.len().alias("n_umis"),
    )
)
print(f"Pairs: {grouped.height}, processing consensus ...", flush=True)

# Build consensus row-by-row (numpy is fast enough)
consensus_seqs = []
for row in grouped.iter_rows(named=True):
    consensus_seqs.append(consensus(row["contigs_list"]))

grouped = grouped.with_columns(
    pl.Series(name="contig", values=consensus_seqs)
).with_columns(
    pl.col("contig").str.len_chars().cast(pl.UInt32).alias("length")
)

# 5. Format output
output = (
    grouped
    .filter(pl.col("length") > 0)
    .with_columns([
        pl.lit("").alias("sbc"),
        (pl.col("cbc") + pl.col("intbc_refined")).alias("umi"),
        pl.lit(SAMPLE_ID).alias("sample_id"),
        pl.col("reads_total").cast(pl.UInt32).alias("reads"),
    ])
    .select(["sbc", "umi", "contig", "length", "sample_id", "reads"])
)

n_unique = output["umi"].n_unique()
print(f"Unique compound UMIs: {n_unique} (must equal row count {output.height})")
assert n_unique == output.height

# 6. Save
out_path = WD / "contigs_segmented_filtered_valid_v3.arrow"
output.write_ipc(out_path)
print(f"Saved to {out_path}")

# Stats
arr = output["length"].to_numpy()
print(f"\nContig length: median={np.median(arr):.0f}, p25={np.percentile(arr,25):.0f}, p75={np.percentile(arr,75):.0f}, max={arr.max()}")
print(f"Frac >= 500: {(arr >= 500).mean():.3f}")
print(f"Frac >= 800: {(arr >= 800).mean():.3f}")

per_cell = (
    output.with_columns(pl.col("umi").str.slice(0, CBC_LEN).alias("cbc"))
    .group_by("cbc").agg(pl.len().alias("n_intbc"))
)
arr2 = per_cell["n_intbc"].to_numpy()
print(f"\nCells: {len(arr2)}, intBCs/cell median={int(np.median(arr2))}, p75={int(np.percentile(arr2,75))}, p90={int(np.percentile(arr2,90))}, p95={int(np.percentile(arr2,95))}, max={int(arr2.max())}")
print(f"Cells with ≥2 intBCs: {(arr2 >= 2).sum()} ({(arr2 >= 2).mean()*100:.1f}%)")
print(f"Cells with ≥3 intBCs: {(arr2 >= 3).sum()} ({(arr2 >= 3).mean()*100:.1f}%)")
