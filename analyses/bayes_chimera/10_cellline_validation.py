# %% [markdown]
# # 10 — Cell-line origin validation (independent ground truth)
#
# Each SC cell came from ONE of the bulks' cell lines:
#   - **4T1** (the 4T1_11 bulk) — has its own 30 reproducibly-validated intBCs.
#   - **F7 lineage** (F7_1_FACS + Fpp4 — they share their intBC set, consistent
#     with two FACS sorts of the same parental population) — 69 shared intBCs
#     plus 1 F7-only.
#
# A clean SC cell has all its intBCs from ONE population. A cell with intBCs
# from both populations is direct cross-cell-line contamination — gold-standard
# truth, independent of our chimera score.
#
# The validation: do the (cell, intBC) pairs flagged as chimera-suspect in
# script 09 (low `validated_match_fraction`) correspond to the
# cross-population inconsistent ones?

# %%
from pathlib import Path
import polars as pl

NY_ROOT = Path("/archive/users/pedro/ny")
BG_OUT = Path("/archive/users/pedro/ny/bayes_chimera_bg")
SCORE_OUT = Path("/archive/users/pedro/ny/bayes_chimera_sc_per_intbc")
OUT = Path("/archive/users/pedro/ny/bayes_chimera_cellline_validation")
OUT.mkdir(parents=True, exist_ok=True)

SC_SAMPLES = ["scc_6_6", "s3_3c"]

# Cell-quality filter: take the top N cellBCs by total UMI count per sample.
# We loaded ~10k cells per SC library, so the top 10k cellBCs by UMI count
# capture the real cells; the rest are background droplets.
TOP_N_CELLS = 10_000
DOMINANCE_RATIO = 0.9            # ≥ 90% of informative UMIs in one population to call clean
MIN_PAIR_READS = 5               # only score (cell, intBC) pairs with ≥ this many reads


def scan_parsed_reads(sample: str) -> pl.LazyFrame | None:
    arrow = NY_ROOT / sample / "parsed_reads.arrow"
    parquet = NY_ROOT / sample / "parsed_reads.parquet"
    if arrow.exists():
        return pl.scan_ipc(arrow)
    if parquet.exists():
        return pl.scan_parquet(parquet)
    return None


# %% [markdown]
# ## Build intBC → cell-line population map (from validated reference)

# %%
ref = pl.read_parquet(BG_OUT / "validated_per_intbc" / "per_intbc_entries.parquet")

per_intbc_libs = (
    ref.group_by("intbc")
    .agg(pl.col("validating_libraries").list.explode().unique().alias("libs"))
)


def classify_population(libs: list[str]) -> str:
    has_4t1 = "4T1_11" in libs
    has_f7 = "F7_1_FACS" in libs or "Fpp4" in libs
    if has_4t1 and has_f7:
        return "shared"
    if has_4t1:
        return "4T1"
    if has_f7:
        return "F7"
    return "unknown"


per_intbc_pop = per_intbc_libs.with_columns(
    pl.col("libs").map_elements(classify_population, return_dtype=pl.String).alias("population")
).select(["intbc", "population"])

print("=== intBC population assignments (validated reference) ===")
print(per_intbc_pop.group_by("population").agg(pl.len().alias("n_intbcs")))


# %% [markdown]
# ## Per-SC-cell intBC support summary

# %%
def cell_summary(sample: str) -> pl.DataFrame:
    pr = scan_parsed_reads(sample)
    if pr is None:
        return pl.DataFrame()

    # Per (cbc, intbc): UMI count.
    per_pair = (
        pr.filter(pl.col("intbc_assigned").is_not_null())
        .group_by(["cbc", pl.col("intbc_assigned").alias("intbc")])
        .agg(pl.col("umi").n_unique().alias("n_umis_in_cell"),
             pl.len().alias("n_reads_in_cell"))
        .collect()
    )
    # Annotate population.
    per_pair = per_pair.join(per_intbc_pop, on="intbc", how="left").with_columns(
        pl.col("population").fill_null("unknown")
    )
    return per_pair


cell_pairs: dict[str, pl.DataFrame] = {}
for sample in SC_SAMPLES:
    print(f"[load] {sample}")
    cell_pairs[sample] = cell_summary(sample)
    cp = cell_pairs[sample]
    print(f"  {cp.height:,} (cell, intBC) pairs across {cp['cbc'].n_unique():,} cells")
    print("  intBC population breakdown:")
    print(cp.group_by("population").agg(pl.len().alias("n_pairs"), pl.col("n_umis_in_cell").sum().alias("total_umis")))


# %% [markdown]
# ## Classify each cell by dominant intBC population (UMI-weighted)

# %%
def classify_cells(per_pair: pl.DataFrame, top_n: int = TOP_N_CELLS) -> pl.DataFrame:
    """Per cell: classify origin using the top-N cells by total UMI count.
    Top-N captures real cells; the long tail is background droplets.
    Then 4T1 vs F7 by population dominance.
    """
    # Total UMIs per cell across ALL its (intBC, population) entries.
    cell_totals = (
        per_pair.group_by("cbc")
        .agg(pl.col("n_umis_in_cell").sum().alias("total_umis"))
        .sort("total_umis", descending=True)
    )
    keep_cbcs = cell_totals.head(top_n).select("cbc")
    print(f"  taking top {top_n:,} cells by total UMI count "
          f"(lowest UMI count in the kept set: {cell_totals.head(top_n)['total_umis'].min()})")

    informative = per_pair.join(keep_cbcs, on="cbc", how="inner")

    per_cell = (
        informative
        .group_by(["cbc", "population"])
        .agg(pl.col("n_umis_in_cell").sum().alias("umis"))
        .pivot(on="population", index="cbc", values="umis", aggregate_function="first")
        .fill_null(0)
    )
    for col in ["4T1", "F7", "shared", "unknown"]:
        if col not in per_cell.columns:
            per_cell = per_cell.with_columns(pl.lit(0).alias(col))

    per_cell = per_cell.join(cell_totals, on="cbc", how="left")
    per_cell = per_cell.with_columns(
        (pl.col("4T1") + pl.col("F7")).alias("informative_umis")
    )
    per_cell = per_cell.with_columns(
        pl.when(pl.col("informative_umis") > 0)
        .then(pl.col("4T1") / pl.col("informative_umis"))
        .otherwise(0.0).alias("frac_4T1"),
        pl.when(pl.col("informative_umis") > 0)
        .then(pl.col("F7") / pl.col("informative_umis"))
        .otherwise(0.0).alias("frac_F7"),
    )
    per_cell = per_cell.with_columns(
        pl.when(pl.col("informative_umis") == 0)
        .then(pl.lit("uninformative"))
        .when(pl.col("frac_4T1") >= DOMINANCE_RATIO)
        .then(pl.lit("4T1"))
        .when(pl.col("frac_F7") >= DOMINANCE_RATIO)
        .then(pl.lit("F7"))
        .otherwise(pl.lit("mixed"))
        .alias("cell_origin")
    )
    return per_cell


cell_origins: dict[str, pl.DataFrame] = {}
for sample, cp in cell_pairs.items():
    print(f"[classify] {sample}")
    cell_origins[sample] = classify_cells(cp)
    print(cell_origins[sample].group_by("cell_origin").agg(pl.len().alias("n_cells")).sort("n_cells", descending=True))


# %% [markdown]
# ## Per-(cell, intBC) consistency: is the intBC's population compatible with the cell's origin?

# %%
def per_pair_consistency(per_pair: pl.DataFrame, cell_class: pl.DataFrame) -> pl.DataFrame:
    joined = per_pair.join(cell_class.select(["cbc", "cell_origin"]), on="cbc", how="inner")
    return joined.with_columns(
        pl.when(pl.col("cell_origin") == "uninformative")
        .then(pl.lit("cell_uninformative"))
        .when(pl.col("cell_origin") == "mixed")
        .then(pl.lit("cell_mixed"))
        .when(pl.col("population") == "unknown")
        .then(pl.lit("intbc_unknown"))
        .when(pl.col("population") == "shared")
        .then(pl.lit("intbc_shared"))
        .when(pl.col("population") == pl.col("cell_origin"))
        .then(pl.lit("consistent"))
        .when(pl.col("cell_origin") == "mixed")
        .then(pl.lit("cell_mixed"))
        .otherwise(pl.lit("INCONSISTENT_cross_population"))
        .alias("consistency_status")
    )


consistencies: dict[str, pl.DataFrame] = {}
print("\n=== Per-(cell, intBC) consistency vs cell origin (UMI-weighted) ===")
for sample in SC_SAMPLES:
    cons = per_pair_consistency(cell_pairs[sample], cell_origins[sample])
    consistencies[sample] = cons
    print(f"\n--- {sample} ---")
    print(
        cons.group_by("consistency_status")
        .agg(pl.len().alias("n_pairs"), pl.col("n_umis_in_cell").sum().alias("total_umis"))
        .sort("n_pairs", descending=True)
    )


# %% [markdown]
# ## Validate the chimera score: do flagged pairs correspond to inconsistent ones?

# %%
print("\n=== Chimera-score (per_transition_mode strategy) vs cell-line consistency (gold-standard) ===")
for sample in SC_SAMPLES:
    score_path = SCORE_OUT / f"{sample}__per_transition_mode__per_intbc_scored.parquet"
    if not score_path.exists():
        print(f"[skip] {sample}: no 09 score file")
        continue
    scores = pl.read_parquet(score_path)
    cons = consistencies[sample]
    merged = scores.join(
        cons.select(["cbc", "intbc", "consistency_status", "population", "n_umis_in_cell"]),
        on=["cbc", "intbc"], how="inner",
    ).filter(pl.col("total_reads") >= 5)

    print(f"\n--- {sample} ({merged.height:,} pairs with ≥5 reads) ---")
    print("Mean of each score by consistency status:")
    has_chain = "modal_chain_support" in merged.columns
    agg_exprs = [
        pl.len().alias("n"),
        pl.col("validated_match_fraction").mean().alias("mean_vmf"),
        pl.col("validated_match_fraction").median().alias("median_vmf"),
        pl.col("canonical_fraction").mean().alias("mean_canon"),
    ]
    if has_chain:
        agg_exprs.append(pl.col("modal_chain_support").mean().alias("mean_chain"))
        agg_exprs.append(
            (pl.col("validated_match_fraction") * pl.col("modal_chain_support"))
            .mean().alias("mean_vmf_x_chain")
        )
    print(
        merged.group_by("consistency_status")
        .agg(*agg_exprs)
        .sort("n", descending=True)
    )

    # Specifically: among INCONSISTENT pairs, what fraction does our score flag?
    inconsistent = merged.filter(pl.col("consistency_status") == "INCONSISTENT_cross_population")
    consistent = merged.filter(pl.col("consistency_status") == "consistent")
    if inconsistent.height > 0:
        n_inc_flagged = inconsistent.filter(pl.col("validated_match_fraction") < 0.1).height
        n_inc_total = inconsistent.height
        print(f"\nINCONSISTENT cross-population pairs: {n_inc_total:,}")
        print(f"  flagged by score (vmf < 0.1): {n_inc_flagged:,} ({100*n_inc_flagged/n_inc_total:.1f}%)")
    if consistent.height > 0:
        n_cons_flagged = consistent.filter(pl.col("validated_match_fraction") < 0.1).height
        n_cons_total = consistent.height
        print(f"CONSISTENT pairs: {n_cons_total:,}")
        print(f"  flagged by score (vmf < 0.1): {n_cons_flagged:,} ({100*n_cons_flagged/n_cons_total:.1f}%)")


# %% [markdown]
# ## Strategy comparison: AUROC per chain-selection strategy
#
# For each strategy file emitted by 09, compute AUROC against the cross-line
# consistency truth labels (CONSISTENT vs INCONSISTENT_cross_population only;
# excludes cell_mixed / intbc_unknown / intbc_shared).

# %%
import numpy as np
from sklearn.metrics import roc_auc_score, average_precision_score

STRATEGIES = ("per_transition_mode", "modal_chain", "graph_max_weight", "viterbi_with_prior")

print("\n=== Per-strategy AUROC comparison ===")
print(f"  {'sample':<10}  {'strategy':<22}  {'n_pos':>6}  {'n_neg':>6}  "
      f"{'mean_vmf_pos':>12}  {'mean_vmf_neg':>12}  {'AUROC':>8}  {'AUPRC':>8}")
print("  " + "-" * 100)

for sample in SC_SAMPLES:
    cons = consistencies[sample]
    for strategy in STRATEGIES:
        score_path = SCORE_OUT / f"{sample}__{strategy}__per_intbc_scored.parquet"
        if not score_path.exists():
            print(f"  {sample:<10}  {strategy:<22}  [missing output]")
            continue
        scores = pl.read_parquet(score_path)
        merged = (
            scores.join(
                cons.select(["cbc", "intbc", "consistency_status"]),
                on=["cbc", "intbc"], how="inner",
            )
            .filter(pl.col("total_reads") >= MIN_PAIR_READS)
            .filter(pl.col("consistency_status").is_in(["consistent", "INCONSISTENT_cross_population"]))
        )
        n_pos = merged.filter(pl.col("consistency_status") == "INCONSISTENT_cross_population").height
        n_neg = merged.filter(pl.col("consistency_status") == "consistent").height
        if n_pos == 0 or n_neg == 0:
            print(f"  {sample:<10}  {strategy:<22}  {n_pos:>6}  {n_neg:>6}  "
                  f"[insufficient class balance]")
            continue
        mean_pos = merged.filter(pl.col("consistency_status") == "INCONSISTENT_cross_population")["validated_match_fraction"].mean()
        mean_neg = merged.filter(pl.col("consistency_status") == "consistent")["validated_match_fraction"].mean()
        y_true = (merged["consistency_status"] == "INCONSISTENT_cross_population").to_numpy().astype(int)
        y_score = 1.0 - merged["validated_match_fraction"].to_numpy()
        auroc = roc_auc_score(y_true, y_score)
        auprc = average_precision_score(y_true, y_score)
        print(f"  {sample:<10}  {strategy:<22}  {n_pos:>6,}  {n_neg:>6,}  "
              f"{mean_pos:>12.4f}  {mean_neg:>12.4f}  {auroc:>8.4f}  {auprc:>8.4f}")


# %% [markdown]
# ## Detailed PR sweep on the canonical strategy (per_transition_mode)

# %%
print("\n=== Precision/recall sweep (per_transition_mode strategy only) ===")
for sample in SC_SAMPLES:
    score_path = SCORE_OUT / f"{sample}__per_transition_mode__per_intbc_scored.parquet"
    if not score_path.exists():
        continue
    scores = pl.read_parquet(score_path)
    cons = consistencies[sample]
    merged = (
        scores.join(
            cons.select(["cbc", "intbc", "consistency_status"]),
            on=["cbc", "intbc"], how="inner",
        )
        .filter(pl.col("total_reads") >= MIN_PAIR_READS)
        .filter(pl.col("consistency_status").is_in(["consistent", "INCONSISTENT_cross_population"]))
    )

    n_pos = merged.filter(pl.col("consistency_status") == "INCONSISTENT_cross_population").height
    n_neg = merged.filter(pl.col("consistency_status") == "consistent").height
    print(f"\n--- {sample}: n_truth_positive (INCONSISTENT) = {n_pos:,}, "
          f"n_truth_negative (consistent) = {n_neg:,} ---")

    if n_pos == 0 or n_neg == 0:
        print("  insufficient class balance for PR sweep")
        continue

    # Sweep thresholds.
    print("  threshold | predicted+ | TP    | precision | recall   | F1")
    print("  ----------+------------+-------+-----------+----------+------")
    base_rate = n_pos / (n_pos + n_neg)
    print(f"  baseline (predict all positive): precision = {base_rate:.3f}")
    for T in [0.05, 0.1, 0.2, 0.3, 0.5, 0.7]:
        flagged = merged.filter(pl.col("validated_match_fraction") < T)
        n_flag = flagged.height
        tp = flagged.filter(pl.col("consistency_status") == "INCONSISTENT_cross_population").height
        precision = tp / max(n_flag, 1)
        recall = tp / max(n_pos, 1)
        f1 = 2 * precision * recall / max(precision + recall, 1e-9)
        print(f"  {T:.2f}     | {n_flag:>10,} | {tp:>5,} | {precision:.4f}    | {recall:.4f}  | {f1:.4f}")

    # AUROC for each candidate score.
    try:
        from sklearn.metrics import roc_auc_score, average_precision_score
        y_true = merged.with_columns(
            (pl.col("consistency_status") == "INCONSISTENT_cross_population").alias("y")
        )["y"].to_numpy()

        candidates = {
            "1 - vmf": 1.0 - merged["validated_match_fraction"].to_numpy(),
        }
        if "modal_chain_support" in merged.columns:
            candidates["1 - chain_support"] = 1.0 - merged["modal_chain_support"].to_numpy()
            candidates["1 - vmf*chain_support"] = (
                1.0 - merged["validated_match_fraction"].to_numpy()
                       * merged["modal_chain_support"].to_numpy()
            )
        for label, y_score in candidates.items():
            try:
                au = roc_auc_score(y_true, y_score)
                ap = average_precision_score(y_true, y_score)
                print(f"  {label:>30}:  AUROC = {au:.4f}  AUPRC = {ap:.4f}")
            except Exception as e:
                print(f"  {label:>30}: failed ({e})")
    except ImportError:
        print("  (sklearn unavailable; skipping AUROC/AUPRC)")


# %% [markdown]
# ## Persist for inspection

# %%
for sample, cons in consistencies.items():
    cons.write_parquet(OUT / f"{sample}__cellline_consistency.parquet")
    cell_origins[sample].write_parquet(OUT / f"{sample}__cell_origin.parquet")
print(f"\nwrote {OUT}")
