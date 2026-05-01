# %% [markdown]
# # 11 — Phase A visualizations
#
# Headline plots with explicit axis limits and shared scales across panels so
# samples can be compared directly. Saved as PNGs to `figures/`.

# %%
from pathlib import Path
import polars as pl
import numpy as np
import matplotlib.pyplot as plt

NY_ROOT = Path("/archive/users/pedro/ny")
SCORE_OUT = NY_ROOT / "bayes_chimera_sc_per_intbc"
VAL_OUT = NY_ROOT / "bayes_chimera_cellline_validation"
FIG_OUT = Path(__file__).parent / "figures"
FIG_OUT.mkdir(parents=True, exist_ok=True)

SC_SAMPLES = ["scc_6_6", "s3_3c"]
SAMPLE_COLORS = {"scc_6_6": "#d62728", "s3_3c": "#1f77b4"}


# %% [markdown]
# ## 1. canonical_fraction histogram, side-by-side per sample (≥5-read pairs)
#
# Side-by-side rather than overlay so the two distributions are independently
# legible. Same x and y limits so the visual comparison is fair.

# %%
sample_data: dict[str, np.ndarray] = {}
for sample in SC_SAMPLES:
    p = SCORE_OUT / f"{sample}__sc_per_intbc_scored.parquet"
    if not p.exists():
        continue
    s = pl.read_parquet(p).filter(pl.col("total_reads") >= 5)
    sample_data[sample] = s["canonical_fraction"].to_numpy()

bins = np.linspace(0, 1, 21)
# Compute global y-max so both panels share scale.
densities = []
for vals in sample_data.values():
    h, _ = np.histogram(vals, bins=bins, density=True)
    densities.append(h.max())
y_max = max(densities) * 1.08 if densities else 1.0

fig, axes = plt.subplots(1, len(sample_data), figsize=(11, 4.5), sharey=True)
if len(sample_data) == 1:
    axes = [axes]
for ax, (sample, vals) in zip(axes, sample_data.items()):
    ax.hist(vals, bins=bins, color=SAMPLE_COLORS[sample], alpha=0.85,
            density=True, edgecolor="white", linewidth=0.5)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, y_max)
    ax.set_xlabel("canonical_fraction")
    ax.set_title(f"{sample} (n = {len(vals):,})")
    ax.grid(alpha=0.3, axis="y")
axes[0].set_ylabel("density")
fig.suptitle("Distribution of canonical_fraction per single-cell sample (≥ 5-read (cell, intBC) pairs)")
fig.tight_layout()
fig.savefig(FIG_OUT / "01_canonical_fraction_hist.png", dpi=150)
plt.close(fig)
print("wrote 01_canonical_fraction_hist.png")


# %% [markdown]
# ## 2. validated_match_fraction by consistency status (s3_3c)
#
# Single panel; explicit y-limit (vmf is bounded 0..1).

# %%
score_path = SCORE_OUT / "s3_3c__sc_per_intbc_scored.parquet"
cons_path = VAL_OUT / "s3_3c__cellline_consistency.parquet"
merged = None
if score_path.exists() and cons_path.exists():
    sc = pl.read_parquet(score_path).filter(pl.col("total_reads") >= 5)
    cons = pl.read_parquet(cons_path).select(["cbc", "intbc", "consistency_status"])
    merged = sc.join(cons, on=["cbc", "intbc"], how="inner")

    order = ["consistent", "INCONSISTENT_cross_population", "cell_mixed", "intbc_unknown"]
    parts = [merged.filter(pl.col("consistency_status") == s)["validated_match_fraction"].to_numpy()
             for s in order]
    parts = [a for a in parts if len(a) > 0]
    labels = [s for s, a in zip(order, parts) if len(a) > 0]
    counts = [len(a) for a in parts]

    fig, ax = plt.subplots(figsize=(8, 4.5))
    bp = ax.boxplot(parts, tick_labels=labels, showfliers=False, patch_artist=True)
    for patch, color in zip(bp["boxes"], ["#2ca02c", "#d62728", "#7f7f7f", "#9467bd"]):
        patch.set_facecolor(color)
        patch.set_alpha(0.5)
    ax.set_ylim(0, 1.05)
    ax.set_ylabel("validated_match_fraction")
    ax.set_title("s3_3c: chimera score vs gold-standard cell-line consistency\n"
                 "(top 10k cells, ≥ 5 reads/pair, 90% dominance threshold for cell origin)")
    new_labels = [f"{l}\nn={c:,}" for l, c in zip(labels, counts)]
    ax.set_xticklabels(new_labels, rotation=15, ha="right")
    ax.grid(alpha=0.3, axis="y")
    fig.tight_layout()
    fig.savefig(FIG_OUT / "02_vmf_by_consistency_s3_3c.png", dpi=150)
    plt.close(fig)
    print("wrote 02_vmf_by_consistency_s3_3c.png")


# %% [markdown]
# ## 3. PR / ROC (s3_3c, against cross-line consistency)
#
# Both panels axis-locked to (0, 1).

# %%
if merged is not None:
    from sklearn.metrics import precision_recall_curve, roc_curve, auc

    truth_subset = merged.filter(
        pl.col("consistency_status").is_in(["consistent", "INCONSISTENT_cross_population"])
    )
    y_true = (truth_subset["consistency_status"] == "INCONSISTENT_cross_population").to_numpy().astype(int)
    y_score = 1.0 - truth_subset["validated_match_fraction"].to_numpy()

    if y_true.sum() > 0 and (1 - y_true).sum() > 0:
        precision, recall, _ = precision_recall_curve(y_true, y_score)
        fpr, tpr, _ = roc_curve(y_true, y_score)
        auprc = auc(recall, precision)
        auroc = auc(fpr, tpr)

        fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
        ax = axes[0]
        ax.plot(recall, precision, color=SAMPLE_COLORS["s3_3c"], lw=2)
        ax.axhline(y_true.mean(), color="grey", ls="--", lw=1, label=f"baseline = {y_true.mean():.3f}")
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.set_xlabel("recall")
        ax.set_ylabel("precision")
        ax.set_title(f"Precision-Recall (s3_3c)\nAUPRC = {auprc:.3f}")
        ax.legend(loc="upper right")
        ax.grid(alpha=0.3)

        ax = axes[1]
        ax.plot(fpr, tpr, color=SAMPLE_COLORS["s3_3c"], lw=2)
        ax.plot([0, 1], [0, 1], color="grey", ls="--", lw=1, label="chance")
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.set_xlabel("FPR")
        ax.set_ylabel("TPR")
        ax.set_title(f"ROC (s3_3c)\nAUROC = {auroc:.3f}")
        ax.legend(loc="lower right")
        ax.grid(alpha=0.3)

        fig.suptitle("Chimera score vs cross-line gold-standard truth (s3_3c, ≥ 5-read pairs)")
        fig.tight_layout()
        fig.savefig(FIG_OUT / "03_pr_roc_s3_3c.png", dpi=150)
        plt.close(fig)
        print(f"wrote 03_pr_roc_s3_3c.png  (AUROC={auroc:.3f}, AUPRC={auprc:.3f})")


# %% [markdown]
# ## 4. Per-cell scatter: frac_4T1 vs informative_umis (top 10k cells per sample)
#
# Same x and y limits across both panels. y log-scaled. Bigger figure so
# individual points are visible.

# %%
panels: dict[str, pl.DataFrame] = {}
for sample in SC_SAMPLES:
    p = VAL_OUT / f"{sample}__cell_origin.parquet"
    if p.exists():
        panels[sample] = pl.read_parquet(p)

if panels:
    # Shared y-limits across panels — explicit range so log scale is readable.
    y_all = np.concatenate([df["informative_umis"].to_numpy() for df in panels.values()])
    y_all = y_all[y_all > 0]
    y_lo, y_hi = 1, max(int(y_all.max() * 1.2), 100)

    fig, axes = plt.subplots(1, len(panels), figsize=(14, 7), sharex=True, sharey=True)
    if len(panels) == 1:
        axes = [axes]
    for ax, (sample, df) in zip(axes, panels.items()):
        inf = df["informative_umis"].to_numpy().astype(float)
        f4t1 = df["frac_4T1"].to_numpy()
        ax.scatter(f4t1, np.maximum(inf, 1), s=8, alpha=0.35, c="#222")
        ax.set_yscale("log")
        ax.set_xlim(-0.02, 1.02)
        ax.set_ylim(y_lo, y_hi)
        ax.set_xlabel("frac_4T1\n(4T1-specific UMIs / [4T1 + F7 informative UMIs])")
        ax.set_title(f"{sample}: top 10k cells (n = {df.height:,})", fontsize=12)
        ax.axvline(0.9, color="green", ls="--", lw=1.2, alpha=0.7,
                   label="90% dominance" if ax is axes[0] else None)
        ax.axvline(0.1, color="green", ls="--", lw=1.2, alpha=0.7)
        ax.grid(alpha=0.3, which="both")
    axes[0].set_ylabel("informative_umis  (log scale)")
    axes[0].legend(loc="upper center")
    fig.suptitle("Cell-line population mixing per cell  "
                 "(0 = pure F7, 1 = pure 4T1; shared axes)", fontsize=13, y=0.99)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(FIG_OUT / "04_cell_population_scatter.png", dpi=150)
    plt.close(fig)
    print("wrote 04_cell_population_scatter.png")


# %% [markdown]
# ## 5. canonical_fraction × validated_match_fraction joint distribution
#
# Same x, y axes AND same log-density colour scale across both panels so the
# densities can be compared visually. Shared colorbar.

# %%
joint_panels: dict[str, tuple[np.ndarray, np.ndarray]] = {}
for sample in SC_SAMPLES:
    p = SCORE_OUT / f"{sample}__sc_per_intbc_scored.parquet"
    if not p.exists():
        continue
    s = pl.read_parquet(p).filter(pl.col("total_reads") >= 5)
    joint_panels[sample] = (
        s["canonical_fraction"].to_numpy(),
        s["validated_match_fraction"].to_numpy(),
    )

if joint_panels:
    # First pass: compute the global vmax across panels using the same gridsize
    # so the colour scale is shared.
    GRID = 30
    counts_per_panel = []
    for cf, vmf in joint_panels.values():
        # Re-derive what hexbin would compute, just for vmin/vmax.
        # Use 2D histogram with the same bin count as a proxy for hexbin density.
        h, _, _ = np.histogram2d(cf, vmf, bins=GRID, range=[[0, 1], [0, 1]])
        counts_per_panel.append(h.max())
    global_max = max(counts_per_panel)

    fig, axes = plt.subplots(
        1, len(joint_panels), figsize=(15, 7), sharex=True, sharey=True
    )
    if len(joint_panels) == 1:
        axes = [axes]
    last_hb = None
    for ax, (sample, (cf, vmf)) in zip(axes, joint_panels.items()):
        hb = ax.hexbin(
            cf, vmf, gridsize=GRID, cmap="Blues", mincnt=1, bins="log",
            extent=(0, 1, 0, 1), vmin=1, vmax=global_max,
        )
        last_hb = hb
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.set_xlabel("canonical_fraction")
        ax.set_title(f"{sample}: n = {len(cf):,} (cell, intBC) pairs (≥ 5 reads)", fontsize=12)
        ax.set_aspect("equal", adjustable="box")
        ax.grid(alpha=0.3)
    axes[0].set_ylabel("validated_match_fraction")
    cbar = fig.colorbar(last_hb, ax=axes, fraction=0.04, pad=0.02)
    cbar.set_label("log₁₀(N pairs per hex)")
    fig.suptitle("Joint distribution: canonical_fraction (structural) × validated_match_fraction (sequence)\n"
                 "shared axes and colour scale", fontsize=13, y=0.99)
    fig.savefig(FIG_OUT / "05_canonical_vs_vmf_hex.png", dpi=150, bbox_inches="tight")
    plt.close(fig)
    print("wrote 05_canonical_vs_vmf_hex.png")


print(f"\nAll figures written to {FIG_OUT}")
