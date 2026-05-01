# %% [markdown]
# # 03 — Per-UMI intBC assignment with chimera-aware filter
#
# Uses per-UMI chimera scores from `02_score_sc.py` (combined-bulk mode) to
# filter UMIs whose consensus pattern looks chimeric, then runs a count-vote
# intBC posterior with multi-read support and margin gates on the survivors.
# Compares to the existing count-vote baseline in each sample's `alleles_pl`.

# %%
from pathlib import Path
import polars as pl

from analyses.bayes_chimera.intbc_posterior import (
    fit_intbc_marginal,
    score_intbc_per_umi,
)

NY_ROOT = Path("/archive/users/pedro/ny")
SCORES_OUT = Path("/archive/users/pedro/ny/bayes_chimera_scores")
REASSIGN_OUT = Path("/archive/users/pedro/ny/bayes_chimera_reassignment")
REASSIGN_OUT.mkdir(parents=True, exist_ok=True)

SC_SAMPLES = ["scc_6_6", "s3_3c"]

# %% [markdown]
# ## Apply the per-UMI posterior (combined-bulk mode)

# %%
results: dict[str, pl.DataFrame] = {}
for sample in SC_SAMPLES:
    arrow = NY_ROOT / sample / "parsed_reads.arrow"
    scores_path = SCORES_OUT / f"{sample}__combined.parquet"
    if not arrow.exists() or not scores_path.exists():
        print(f"[skip] {sample}: missing inputs")
        continue
    print(f"[posterior] {sample}")
    reads = pl.scan_ipc(arrow)
    scores = pl.read_parquet(scores_path)
    intbc_marg = fit_intbc_marginal(reads)

    out = score_intbc_per_umi(
        reads_ldf=reads,
        umi_chimera_scores=scores,
        intbc_marginal=intbc_marg,
        group_cols=("sbc", "umi"),
        q=0.01,
        decision_threshold=2.0,
        min_read_support=2,
        p_chimera_max=0.5,
    )
    out.write_parquet(REASSIGN_OUT / f"{sample}__per_umi.parquet")
    results[sample] = out
    print(f"  {out.height:,} UMIs")

# %% [markdown]
# ## Compare to count-vote baseline

# %%
def baseline(sample: str) -> pl.DataFrame:
    return (
        pl.read_parquet(NY_ROOT / sample / "alleles_pl.parquet")
        .select(["sbc", "umi", pl.col("intbc_assigned").alias("intbc_baseline")])
        .unique(subset=["sbc", "umi"])
    )


for sample, weighted in results.items():
    base = baseline(sample)
    joined = weighted.join(base, on=["sbc", "umi"], how="left").with_columns(
        (pl.col("intbc_assigned") == pl.col("intbc_baseline")).alias("agree_with_baseline")
    )
    print(f"\n=== {sample} ===")
    print(f"UMIs (per-UMI posterior): {joined.height:,}")
    print("agreement with count-vote baseline:")
    print(joined.group_by("agree_with_baseline").agg(pl.len().alias("n")))
    print("intbc_low_support distribution:")
    print(joined.group_by("intbc_low_support").agg(pl.len().alias("n")))
    print("rejection reasons:")
    print(joined.group_by("reason").agg(pl.len().alias("n")))

# %% [markdown]
# ## R_min sweep — recall/precision trade-off

# %%
def sweep_r_min(sample: str, values=(1, 2, 3)) -> pl.DataFrame:
    arrow = NY_ROOT / sample / "parsed_reads.arrow"
    scores_path = SCORES_OUT / f"{sample}__combined.parquet"
    reads = pl.scan_ipc(arrow)
    scores = pl.read_parquet(scores_path)
    intbc_marg = fit_intbc_marginal(reads)
    rows = []
    for r in values:
        out = score_intbc_per_umi(
            reads_ldf=reads,
            umi_chimera_scores=scores,
            intbc_marginal=intbc_marg,
            min_read_support=r,
        )
        rows.append({
            "R_min": r,
            "n_umis": out.height,
            "n_assigned": out.filter(pl.col("intbc_assigned").is_not_null()).height,
            "n_low_support": out.filter(pl.col("intbc_low_support")).height,
            "n_chimera_rejected": out.filter(pl.col("reason") == "chimeric_umi").height,
        })
    return pl.DataFrame(rows)


for sample in SC_SAMPLES:
    if sample in results:
        print(f"\n=== R_min sweep on {sample} ===")
        print(sweep_r_min(sample))

# %% [markdown]
# ## Cross-library agreement on shared intBCs (TODO)
#
# For intBCs present in BOTH the SC sample and a bulk library, does the
# per-UMI posterior agree with the bulk consensus more often than the
# count-vote baseline did?
