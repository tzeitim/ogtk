"""v3: per-(cell, intBC) representative = de Bruijn graph assembly across all per-UMI
contigs of the pair. Reuses fracture's existing `assemble_umis` machinery at the
(cell, intBC) grouping level.

For pairs with only 1 UMI, assembly with min_coverage=1 should pass the contig through.
For multi-UMI pairs, the k-mer graph picks a consensus path through the per-UMI contigs.
"""
import polars as pl
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, '/home/gruengroup/pedro/src/ogtk')
# Register the polars `pp` namespace
from ogtk.ltr.fracture.pipeline import api_ext  # noqa: F401

WD = Path("/home/gruengroup/pedro/projects/lt/workdir/20260202_pe/s3_3c")
SAMPLE_ID = "s3_3c"
CBC_LEN = 16
VMF_THRESHOLD = 0.3
START_ANCHOR = "GCAGCCGACTCCAGC"
END_ANCHOR = "CTGCTCACCTAT"

# Assembly parameters
ASSEMBLY_K = 21          # k-mer size — smaller than fracture's 36 because per-UMI contigs are cleaner
ASSEMBLY_MIN_COV = 1     # k-mer coverage threshold — must be 1 to handle single-UMI pairs

# 1. Per-UMI contigs (chimera_filter survivors)
contigs = pl.read_ipc(WD / "contigs_segmented_filtered_valid.arrow")
contigs = contigs.with_columns(pl.col("umi").str.slice(0, CBC_LEN).alias("cbc"))
print(f"Per-UMI contigs: {contigs.height}", flush=True)

# 2. Refined intBC per UMI (compound)
refined = (
    pl.read_parquet(WD / "intermediate/intbc_assigned_refined.parquet")
    .filter(pl.col("intbc_refined").is_not_null())
    .select(["umi", "intbc_refined"])
)

# 3. Join contigs with refined intBC
contigs_with_intbc = contigs.join(refined, on="umi", how="inner")
print(f"After join with refined intBC: {contigs_with_intbc.height} UMIs", flush=True)

# 4. Apply vmf gate
scores = pl.read_parquet(WD / "bayes_chimera_scores.parquet")
surviving_pairs = (
    scores
    .filter(pl.col("validated_match_fraction") >= VMF_THRESHOLD)
    .select(["cbc", "intbc"])
    .rename({"intbc": "intbc_refined"})
)
contigs_filtered = contigs_with_intbc.join(surviving_pairs, on=["cbc", "intbc_refined"], how="inner")
n_pairs = contigs_filtered.select(["cbc", "intbc_refined"]).unique().height
print(f"After vmf gate: {contigs_filtered.height} per-UMI contigs in {n_pairs} (cell, intBC) pairs", flush=True)

# Distribution of UMIs per pair (assembly input depth)
umis_per_pair = (
    contigs_filtered.group_by(["cbc", "intbc_refined"]).agg(pl.len().alias("n_umis"))
    .get_column("n_umis").to_numpy()
)
print(f"UMIs per pair: median={int(np.median(umis_per_pair))}, p75={int(np.percentile(umis_per_pair,75))}, p90={int(np.percentile(umis_per_pair,90))}, max={int(umis_per_pair.max())}")
print(f"  pairs with 1 UMI: {(umis_per_pair == 1).sum()} ({(umis_per_pair == 1).mean()*100:.1f}%)")
print(f"  pairs with ≥2 UMIs: {(umis_per_pair >= 2).sum()} ({(umis_per_pair >= 2).mean()*100:.1f}%)")
print()

# 5. Run de Bruijn assembly per (cell, intBC) on per-UMI contigs
print(f"Running de Bruijn assembly per pair (k={ASSEMBLY_K}, min_cov={ASSEMBLY_MIN_COV}) ...", flush=True)
assembled = (
    contigs_filtered
    .lazy()
    .pp.assemble_umis(
        col_name="contig",
        k=ASSEMBLY_K,
        min_coverage=ASSEMBLY_MIN_COV,
        method="shortest_path",
        start_anchor=START_ANCHOR,
        end_anchor=END_ANCHOR,
        min_length=None,
        auto_k=False,
        groups=['cbc', 'intbc_refined'],
        modality='single-molecule',  # respects custom `groups`
        do_trim=True,
        only_largest=True,
    )
    .collect()
)
print(f"Assembly produced: {assembled.height} rows (one per (cell, intBC) input)", flush=True)
print(assembled.head(5))
print()

# `assembled` schema: cbc, intbc_refined, contig (after assembly).
# `contig` may be null/empty if assembly failed (no path found).
# Compute lengths and filter to successful assemblies.
assembled = assembled.with_columns(
    pl.col("contig").str.len_chars().fill_null(0).alias("length")
)
n_total = assembled.height
n_success = assembled.filter(pl.col("length") > 0).height
print(f"Successful assemblies: {n_success} / {n_total} ({n_success/n_total*100:.1f}%)")
print(f"Failed (empty/null): {n_total - n_success}")
print()

if n_success == 0:
    print("WARNING: no successful assemblies. Check parameters.")
    print("First failing row:", assembled.head(1).to_dict(as_series=False))
    sys.exit(1)

# 6. Format output (matches v1/v2 schema)
output = (
    assembled
    .filter(pl.col("length") > 0)
    .with_columns([
        pl.col("length").cast(pl.UInt32),
        pl.lit("").alias("sbc"),
        (pl.col("cbc") + pl.col("intbc_refined")).alias("umi"),
        pl.lit(SAMPLE_ID).alias("sample_id"),
        pl.lit(1).cast(pl.UInt32).alias("reads"),
    ])
    .select(["sbc", "umi", "contig", "length", "sample_id", "reads"])
)

n_unique = output["umi"].n_unique()
print(f"Unique compound UMIs: {n_unique} (must equal row count {output.height})")
assert n_unique == output.height

# 7. Save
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
