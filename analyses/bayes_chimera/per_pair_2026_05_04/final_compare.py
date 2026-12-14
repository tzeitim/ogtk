"""Final comparison: baseline + v1 + v2 + v3 (all at min_molecule_len=500).
Reports pair counts, cell counts, per-cell intBC distribution, and character matrix density.
"""
import polars as pl
from pathlib import Path
import numpy as np

WD = Path("/home/gruengroup/pedro/projects/lt/workdir/20260202_pe/s3_3c")

VERSIONS = {
    "baseline (per-UMI, min=500)": WD / "backup_per_umi",
    "v1 (longest valid read, min=500)": WD / "v1_results",
    "v2 (longest per-UMI contig, min=500)": WD / "v2_results",
    "v3 (per-position consensus, min=500)": WD / "v3_results",
}


def char_matrix_density(charmat_path: Path):
    if not charmat_path.exists():
        return None, None, None
    cm = pl.read_parquet(charmat_path)
    n_rows = cm.height
    cols = [c for c in cm.columns if c not in ("cellBC", "index")]
    n_cols = len(cols)
    if n_rows == 0 or n_cols == 0:
        return 0.0, n_rows, n_cols
    informative = 0
    for c in cols:
        col_data = cm[c].cast(pl.Int64, strict=False).fill_null(-1)
        informative += int((col_data != -1).sum())
    density = informative / (n_rows * n_cols) * 100
    return density, n_rows, n_cols


print("=" * 130)
print(f"{'VERSION':40s} {'pairs':>7s} {'cells':>7s} {'med':>4s} {'p75':>4s} {'p90':>4s} {'p95':>4s} "
      f"{'≥2%':>5s} {'≥3%':>5s} {'CharMat density':>20s}")
print("-" * 130)

for label, dir_path in VERSIONS.items():
    apl_path = dir_path / "alleles_pl.parquet"
    if not apl_path.exists():
        print(f"{label:40s}  [missing alleles_pl.parquet]")
        continue
    apl = pl.read_parquet(apl_path)
    # Apply min_molecule_len=500 filter uniformly to make sure comparison is honest
    if "Seq" in apl.columns:
        apl_filt = apl.filter(pl.col("Seq").str.len_chars() >= 500)
    else:
        apl_filt = apl
    pairs = apl_filt.select(["cellBC", "intBC"]).unique()
    n_pairs = pairs.height
    per_cell = pairs.group_by("cellBC").agg(pl.col("intBC").n_unique().alias("n"))
    arr = per_cell["n"].to_numpy()
    n_cells = len(arr)
    if n_cells == 0:
        print(f"{label:40s} {n_pairs:>7d} {n_cells:>7d}  EMPTY")
        continue
    med = int(np.median(arr))
    p75 = int(np.percentile(arr, 75))
    p90 = int(np.percentile(arr, 90))
    p95 = int(np.percentile(arr, 95))
    ge2 = (arr >= 2).mean() * 100
    ge3 = (arr >= 3).mean() * 100

    # Char matrix density (use span_unedited)
    cm_path = dir_path / "trees" / "test" / "span_unedited" / "character_matrix.parquet"
    density, n_r, n_c = char_matrix_density(cm_path)
    cm_str = f"{density:.1f}% ({n_r}x{n_c})" if density is not None else "n/a"

    print(f"{label:40s} {n_pairs:>7d} {n_cells:>7d} {med:>4d} {p75:>4d} {p90:>4d} {p95:>4d} "
          f"{ge2:>5.1f} {ge3:>5.1f} {cm_str:>20s}")
print("=" * 130)
print()

# Also show the input contigs file stats (per-pair contigs before alignment)
print("\nInput contigs (per-pair before alignment):")
print("-" * 100)
for label, dir_path in VERSIONS.items():
    cnt_path = dir_path / "contigs_segmented_filtered_valid.arrow"
    if not cnt_path.exists():
        continue
    cnt = pl.read_ipc(cnt_path)
    arr = cnt["length"].to_numpy()
    print(f"  {label:40s}: rows={cnt.height:>6d}, length median={int(np.median(arr)):>4d}, p25={int(np.percentile(arr,25)):>4d}, "
          f"p75={int(np.percentile(arr,75)):>4d}, max={int(arr.max()):>4d}, ≥500={(arr>=500).mean()*100:.1f}%")
