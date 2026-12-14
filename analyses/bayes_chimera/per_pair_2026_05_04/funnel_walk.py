"""Walk distinct intBCs per cellBC across pipeline stages on s3_3c."""
import polars as pl
from pathlib import Path

WD = Path("/home/gruengroup/pedro/projects/lt/workdir/20260202_pe/s3_3c")


def summarize_cell_intbc(df: pl.DataFrame, cell_col: str, intbc_col: str, label: str) -> dict:
    """Compute per-cell distinct intBC distribution."""
    per_cell = (
        df.lazy()
        .filter(pl.col(intbc_col).is_not_null())
        .group_by(cell_col)
        .agg(pl.col(intbc_col).n_unique().alias("n_intbc"))
        .collect()
    )
    n_cells = per_cell.height
    if n_cells == 0:
        return {"label": label, "n_cells": 0}
    s = per_cell["n_intbc"].describe()
    p = per_cell["n_intbc"].to_numpy()
    import numpy as np
    return {
        "label": label,
        "n_cells": n_cells,
        "n_pairs": df.lazy().filter(pl.col(intbc_col).is_not_null()).select([cell_col, intbc_col]).unique().collect().height,
        "median": int(np.median(p)),
        "p75": int(np.percentile(p, 75)),
        "p90": int(np.percentile(p, 90)),
        "p95": int(np.percentile(p, 95)),
        "max": int(p.max()),
        "mean": round(p.mean(), 2),
        "frac_ge_2": round((p >= 2).mean(), 3),
        "frac_ge_3": round((p >= 3).mean(), 3),
    }


results = []

# Stage 1: parsed_reads (raw, per-read intbc — as observed in fastq)
print("Stage 1: parsed_reads.arrow (raw per-read intbc) ...", flush=True)
ldf = pl.scan_ipc(WD / "parsed_reads.arrow")
# raw observed intbc — what's in the read before any filter
raw = ldf.select(["cbc", "intbc"]).filter(pl.col("intbc").is_not_null()).collect()
results.append(summarize_cell_intbc(raw, "cbc", "intbc", "1. parsed_reads (raw per-read intbc)"))

# Stage 1b: parsed_reads with intbc_assigned (post per-UMI vote)
print("Stage 1b: parsed_reads with intbc_assigned (per-UMI dominant vote) ...", flush=True)
assigned = ldf.select(["cbc", "umi", "intbc_assigned"]).filter(pl.col("intbc_assigned").is_not_null()).unique(subset=["cbc", "umi"]).collect()
results.append(summarize_cell_intbc(assigned, "cbc", "intbc_assigned", "1b. parsed_reads (intbc_assigned per-UMI)"))

# Stage 1c: parsed_reads with intbc_valid_read (post intbc_filter min_fraction gate)
print("Stage 1c: parsed_reads with intbc_valid_read=True (post-filter survivors) ...", flush=True)
valid_reads = ldf.filter(pl.col("intbc_valid_read") == True).select(["cbc", "umi", "intbc_assigned"]).unique(subset=["cbc", "umi"]).collect()
results.append(summarize_cell_intbc(valid_reads, "cbc", "intbc_assigned", "1c. parsed_reads (intbc_valid_read=True UMIs)"))

# Stage 2: bayes_chimera_scores (post-refine + vmf gate, per-(cell,intbc))
print("Stage 2: bayes_chimera_scores.parquet (post-refine, all pairs) ...", flush=True)
bcs = pl.read_parquet(WD / "bayes_chimera_scores.parquet")
results.append(summarize_cell_intbc(bcs, "cbc", "intbc", "2. bayes_chimera_scores (all (cell,intbc) pairs)"))
# Post-vmf >= 0.3
bcs_vmf = bcs.filter(pl.col("validated_match_fraction") >= 0.3)
results.append(summarize_cell_intbc(bcs_vmf, "cbc", "intbc", "2b. bayes_chimera_scores (vmf>=0.3 survivors)"))

# Stage 3: alleles_pl (per-UMI alignment output)
print("Stage 3: alleles_pl.parquet (per-UMI alleles after alignment) ...", flush=True)
alleles = pl.read_parquet(WD / "alleles_pl.parquet")
results.append(summarize_cell_intbc(alleles, "cellBC", "intBC", "3. alleles_pl (per-UMI alleles)"))

# Stage 3b: apply min_molecule_len = 500 to see impact
print("Stage 3b: alleles_pl with Seq length >= 500 (min_molecule_len gate) ...", flush=True)
alleles_long = alleles.filter(pl.col("Seq").str.len_chars() >= 500)
results.append(summarize_cell_intbc(alleles_long, "cellBC", "intBC", "3b. alleles_pl with Seq>=500 (min_molecule_len)"))

# Show length distribution on alleles_pl
import numpy as np
seq_lens = alleles["Seq"].str.len_chars().to_numpy()
print(f"\nalleles_pl Seq length: median={np.median(seq_lens):.0f}, p25={np.percentile(seq_lens,25):.0f}, p75={np.percentile(seq_lens,75):.0f}")
print(f"  frac>=500: {(seq_lens>=500).mean():.3f}, frac>=300: {(seq_lens>=300).mean():.3f}, frac>=200: {(seq_lens>=200).mean():.3f}")

# Stage 4: alleles_pl_collapsed_span_unedited (final tree input)
print("\nStage 4: alleles_pl_collapsed_span_unedited.parquet (final tree input, span_unedited) ...", flush=True)
collapsed_u = pl.read_parquet(WD / "alleles_pl_collapsed_span_unedited.parquet")
results.append(summarize_cell_intbc(collapsed_u, "cellBC", "intBC", "4u. collapsed (span_unedited)"))

print("Stage 4: alleles_pl_collapsed_span_use.parquet (span_use) ...", flush=True)
collapsed_s = pl.read_parquet(WD / "alleles_pl_collapsed_span_use.parquet")
results.append(summarize_cell_intbc(collapsed_s, "cellBC", "intBC", "4s. collapsed (span_use)"))

# Print the funnel
print("\n" + "=" * 110)
print(f"{'STAGE':50s} {'cells':>8s} {'pairs':>10s} {'med':>4s} {'p75':>4s} {'p90':>4s} {'max':>5s} {'mean':>6s} {'>=2':>6s} {'>=3':>6s}")
print("=" * 110)
for r in results:
    print(f"{r['label']:50s} {r['n_cells']:>8d} {r['n_pairs']:>10d} {r['median']:>4d} {r['p75']:>4d} {r['p90']:>4d} {r['max']:>5d} {r['mean']:>6.2f} {r['frac_ge_2']:>6.3f} {r['frac_ge_3']:>6.3f}")
print("=" * 110)

# Also: distribution of UMIs per (cell, intbc) at alleles_pl stage — to assess
# whether min_umis_per_cell threshold matters
print("\n\nUMIs per (cell, intBC) distribution in alleles_pl:")
umis_per_pair = (
    alleles.group_by(["cellBC", "intBC"])
    .agg(pl.col("UMI").n_unique().alias("n_umis"))
    .get_column("n_umis").to_numpy()
)
print(f"  median={np.median(umis_per_pair):.0f}, mean={umis_per_pair.mean():.2f}, p75={np.percentile(umis_per_pair,75):.0f}, max={umis_per_pair.max()}")
print(f"  frac with 1 UMI: {(umis_per_pair == 1).mean():.3f}")
print(f"  frac with >=2 UMIs: {(umis_per_pair >= 2).mean():.3f}")
print(f"  frac with >=4 UMIs: {(umis_per_pair >= 4).mean():.3f}")
