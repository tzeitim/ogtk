"""v2: per-(cell, intBC) representative = longest per-UMI CONTIG (from chimera_filter
output) across all UMIs of the pair.

Differs from v1 in that we use the fracture+chimera_filter cleaned per-UMI contigs
as the candidates, rather than raw reads. So per-UMI cleanup is preserved.
"""
import polars as pl
from pathlib import Path
import numpy as np

WD = Path("/home/gruengroup/pedro/projects/lt/workdir/20260202_pe/s3_3c")
SAMPLE_ID = "s3_3c"
CBC_LEN = 16
VMF_THRESHOLD = 0.3

# 1. Per-UMI contigs (chimera_filter survivors). umi here is the 28-char compound (cbc + umi_only).
contigs = pl.read_ipc(WD / "contigs_segmented_filtered_valid.arrow")
contigs = contigs.with_columns(
    pl.col("umi").str.slice(0, CBC_LEN).alias("cbc"),
)
print(f"Per-UMI contigs: {contigs.height}", flush=True)

# 2. Refined intBC keyed by (cbc, umi-compound). Join on the compound umi.
refined = (
    pl.read_parquet(WD / "intermediate/intbc_assigned_refined.parquet")
    .filter(pl.col("intbc_refined").is_not_null())
    .select(["cbc", "umi", "intbc_refined"])
)

# 3. Join contigs with refined intBC on compound umi
contigs_with_intbc = contigs.join(refined.select(["umi", "intbc_refined"]), on="umi", how="inner")
print(f"After join with refined intBC: {contigs_with_intbc.height} UMIs", flush=True)

# 4. Apply vmf gate (only surviving pairs)
scores = pl.read_parquet(WD / "bayes_chimera_scores.parquet")
surviving_pairs = (
    scores
    .filter(pl.col("validated_match_fraction") >= VMF_THRESHOLD)
    .select(["cbc", "intbc"])
    .rename({"intbc": "intbc_refined"})
)
contigs_filtered = contigs_with_intbc.join(surviving_pairs, on=["cbc", "intbc_refined"], how="inner")
n_pairs = contigs_filtered.select(["cbc", "intbc_refined"]).unique().height
print(f"After vmf gate: {contigs_filtered.height} UMIs in {n_pairs} (cell, intBC) pairs", flush=True)

# 5. Pick longest contig per (cbc, intbc_refined)
best = (
    contigs_filtered
    .sort("length", descending=True)
    .group_by(["cbc", "intbc_refined"], maintain_order=True)
    .head(1)
)
print(f"Per-pair representatives (longest per-UMI contig): {best.height}", flush=True)

# 6. Format output (matches v1 schema for plug_cassiopeia)
output = (
    best
    .with_columns([
        pl.lit("").alias("sbc"),
        (pl.col("cbc") + pl.col("intbc_refined")).alias("umi"),
        pl.lit(SAMPLE_ID).alias("sample_id"),
    ])
    .select(["sbc", "umi", "contig", "length", "sample_id", "reads"])
)

n_unique = output["umi"].n_unique()
print(f"Unique compound UMIs: {n_unique} (must equal row count {output.height})", flush=True)
assert n_unique == output.height

# 7. Save
out_path = WD / "contigs_segmented_filtered_valid_v2.arrow"
output.write_ipc(out_path)
print(f"Saved to {out_path}", flush=True)

# Stats
arr = output["length"].to_numpy()
print(f"\nContig length: median={np.median(arr):.0f}, p25={np.percentile(arr,25):.0f}, p75={np.percentile(arr,75):.0f}, max={arr.max()}")
print(f"Frac >= 500: {(arr >= 500).mean():.3f}")
print(f"Frac >= 800: {(arr >= 800).mean():.3f}")
per_cell = (
    output
    .with_columns(pl.col("umi").str.slice(0, CBC_LEN).alias("cbc"))
    .group_by("cbc").agg(pl.len().alias("n_intbc"))
)
arr2 = per_cell["n_intbc"].to_numpy()
print(f"\nCells: {len(arr2)}, intBCs/cell median={int(np.median(arr2))}, p75={int(np.percentile(arr2,75))}, p90={int(np.percentile(arr2,90))}, p95={int(np.percentile(arr2,95))}, max={int(arr2.max())}")
print(f"Cells with ≥2 intBCs: {(arr2 >= 2).sum()} ({(arr2 >= 2).mean()*100:.1f}%)")
print(f"Cells with ≥3 intBCs: {(arr2 >= 3).sum()} ({(arr2 >= 3).mean()*100:.1f}%)")
