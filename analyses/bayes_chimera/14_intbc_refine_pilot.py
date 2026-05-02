# %% [markdown]
# # 14 — intBC re-assignment pilot
#
# Pilot of `intbc_refine`: replace the upstream count-vote intBC with a
# sequence-content vote against the bulk per-intBC validated reference.
#
# Validation strategy:
#   1. Run refine on s3_3c.
#   2. Compare refined assignments to original count-vote: how many UMIs change?
#      In which direction (toward or away from cross-line consistency)?
#   3. Re-aggregate per (cbc, intbc_refined) and re-score (vmf).
#   4. Run the cell-line gold-standard validation under refined intBCs.
#   5. Compare AUROC: refined vs original.
#
# If refined AUROC ≥ original, the refinement is worth integrating into the
# pipeline. Otherwise we ship the per-(cell, intBC) chimera filter alone.

# %%
from pathlib import Path
import polars as pl

from analyses.bayes_chimera.intbc_refine import refine_intbc_per_umi, reassignment_summary
from analyses.bayes_chimera.chimera_scorer import (
    aggregate_chain_per_cell_intbc,
    canonical_path_transitions,
)

NY_ROOT = Path("/archive/users/pedro/ny")
BG_OUT = NY_ROOT / "bayes_chimera_bg"
SCORE_OUT = NY_ROOT / "bayes_chimera_sc_per_intbc_refined"
SCORE_OUT.mkdir(parents=True, exist_ok=True)
VAL_OUT = NY_ROOT / "bayes_chimera_cellline_validation"

CASSETTE_TYPE = "5mer"
SC_SAMPLES = ["scc_6_6", "s3_3c"]


def scan_parsed_reads(sample: str) -> pl.LazyFrame | None:
    arrow = NY_ROOT / sample / "parsed_reads.arrow"
    parquet = NY_ROOT / sample / "parsed_reads.parquet"
    if arrow.exists():
        return pl.scan_ipc(arrow)
    if parquet.exists():
        return pl.scan_parquet(parquet)
    return None


# %% [markdown]
# ## Load the per-intBC validated reference

# %%
ref = pl.read_parquet(BG_OUT / "validated_per_intbc" / "per_intbc_entries.parquet")
print(f"reference: {ref.height:,} entries × {ref['intbc'].n_unique():,} intBCs")


# %% [markdown]
# ## Run refine on each SC sample

# %%
refined_per_sample: dict[str, pl.DataFrame] = {}
for sample in SC_SAMPLES:
    pr = scan_parsed_reads(sample)
    asm_p = NY_ROOT / sample / "intermediate" / "assembled_debug.parquet"
    if pr is None or not asm_p.exists():
        print(f"[skip] {sample}: missing inputs")
        continue
    print(f"[refine] {sample}")
    refined = refine_intbc_per_umi(
        pr, pl.scan_parquet(asm_p), ref,
        cassette_type=CASSETTE_TYPE,
    )
    refined_per_sample[sample] = refined
    s = reassignment_summary(refined)
    print(f"  total UMIs:     {s['n_total_umis']:,}")
    print(f"  unchanged:      {s['n_unchanged']:,}  ({100*s['n_unchanged']/s['n_total_umis']:.1f}%)")
    print(f"  reassigned:     {s['n_changed']:,}  ({100*s['frac_changed']:.1f}%)")
    print(f"  unassignable:   {s['n_unassignable']:,}  ({100*s['frac_unassignable']:.1f}%)")
    refined.write_parquet(SCORE_OUT / f"{sample}__refined_intbcs.parquet")


# %% [markdown]
# ## Re-aggregate + score per (cbc, refined_intbc)
#
# Rebuild the per-(cell, intBC) chimera score, but using `intbc_refined`
# instead of `intbc_assigned`. Compare AUROC against the original.

# %%
from analyses.bayes_chimera.chimera_scorer import (
    _per_umi_canonical_consensuses,
    _strategy_graph_path,
)


def reaggregate_and_score(sample: str, refined: pl.DataFrame, strategy: str = "graph_max_weight") -> pl.DataFrame:
    """Re-aggregate per (cbc, intbc_refined) and score against the bulk reference.

    Mirrors the production aggregate_chain_per_cell_intbc but injects the
    refined intBC by joining `(cbc, umi) → intbc_refined` onto the per-UMI
    canonical consensuses (overriding the parsed_reads intbc_assigned column).
    """
    pr = scan_parsed_reads(sample)
    asm = pl.scan_parquet(NY_ROOT / sample / "intermediate" / "assembled_debug.parquet")

    # Build a synthetic parsed_reads-like LazyFrame whose intbc_assigned column
    # is the refined intBC (per cbc, umi). Drop UMIs marked unassignable.
    refined_lookup = (
        refined
        .filter(pl.col("intbc_refined").is_not_null())
        .select(["cbc", "umi", pl.col("intbc_refined").alias("intbc_assigned_refined")])
    )

    # Replace intbc_assigned in parsed_reads with intbc_refined.
    pr_modified = (
        pr.join(refined_lookup.lazy(), on=["cbc", "umi"], how="inner")
        .with_columns(pl.col("intbc_assigned_refined").alias("intbc_assigned"))
        .drop("intbc_assigned_refined")
    )

    cons = aggregate_chain_per_cell_intbc(
        pr_modified, asm, CASSETTE_TYPE,
        strategy=strategy,
    )
    from analyses.bayes_chimera.chimera_scorer import canonical_path_transitions
    canon_consec = set(canonical_path_transitions(CASSETTE_TYPE))

    marked = cons.with_columns(
        pl.struct(["start_meta", "end_meta"]).map_elements(
            lambda s: (s["start_meta"], s["end_meta"]) in canon_consec,
            return_dtype=pl.Boolean,
        ).alias("is_canonical_consec"),
    )
    val = ref.select(
        ["intbc", "start_meta", "end_meta", "consensus_seq",
         pl.lit(True).alias("_validated_match_per_intbc")]
    )
    marked = marked.join(
        val, on=["intbc", "start_meta", "end_meta", "consensus_seq"], how="left"
    ).with_columns(pl.col("_validated_match_per_intbc").fill_null(False))

    return (
        marked.group_by(["cbc", "intbc"])
        .agg(
            pl.col("n_reads").sum().alias("total_reads"),
            pl.col("n_reads").filter(pl.col("is_canonical_consec")).sum().alias("canonical_reads"),
            pl.col("n_reads").filter(pl.col("_validated_match_per_intbc")).sum().alias("validated_reads"),
            pl.len().alias("n_transitions_covered"),
        )
        .with_columns(
            (pl.col("canonical_reads") / pl.col("total_reads")).alias("canonical_fraction"),
            (pl.col("validated_reads") / pl.col("total_reads")).alias("validated_match_fraction"),
        )
    )


for sample, refined in refined_per_sample.items():
    print(f"\n[score-refined] {sample}")
    scored = reaggregate_and_score(sample, refined, strategy="graph_max_weight")
    out = SCORE_OUT / f"{sample}__refined__per_intbc_scored.parquet"
    scored.write_parquet(out)
    print(f"  wrote {out}  (n_pairs = {scored.height:,})")


# %% [markdown]
# ## Validate refined assignment against the gold-standard cell-line truth

# %%
from sklearn.metrics import roc_auc_score, average_precision_score

print("\n=== Refined intBC: AUROC vs gold-standard cell-line consistency ===")
print(f"  {'sample':<10} {'pipeline':<25} {'n_pos':>6} {'n_neg':>6} {'AUROC':>8} {'AUPRC':>8}")
print("  " + "-" * 75)

for sample in SC_SAMPLES:
    cons_path = VAL_OUT / f"{sample}__cellline_consistency.parquet"
    if not cons_path.exists():
        print(f"  {sample:<10}  [no validation labels available]")
        continue
    cons = pl.read_parquet(cons_path)

    # Original (count-vote) baseline
    orig_score_path = NY_ROOT / "bayes_chimera_sc_per_intbc" / f"{sample}__graph_max_weight__per_intbc_scored.parquet"
    if orig_score_path.exists():
        orig_scores = pl.read_parquet(orig_score_path)
        orig_merged = (
            orig_scores.join(cons.select(["cbc","intbc","consistency_status"]), on=["cbc","intbc"], how="inner")
            .filter(pl.col("total_reads") >= 5)
            .filter(pl.col("consistency_status").is_in(["consistent","INCONSISTENT_cross_population"]))
        )
        if orig_merged.height > 0:
            y = (orig_merged["consistency_status"] == "INCONSISTENT_cross_population").to_numpy().astype(int)
            s = 1.0 - orig_merged["validated_match_fraction"].to_numpy()
            n_pos = int(y.sum()); n_neg = int(len(y) - n_pos)
            if n_pos and n_neg:
                au = roc_auc_score(y, s); ap = average_precision_score(y, s)
                print(f"  {sample:<10} {'count-vote (baseline)':<25} {n_pos:>6,} {n_neg:>6,} {au:>8.4f} {ap:>8.4f}")

    # Refined
    refined_score_path = SCORE_OUT / f"{sample}__refined__per_intbc_scored.parquet"
    if refined_score_path.exists():
        ref_scores = pl.read_parquet(refined_score_path)
        ref_merged = (
            ref_scores.join(cons.select(["cbc","intbc","consistency_status"]), on=["cbc","intbc"], how="inner")
            .filter(pl.col("total_reads") >= 5)
            .filter(pl.col("consistency_status").is_in(["consistent","INCONSISTENT_cross_population"]))
        )
        if ref_merged.height > 0:
            y = (ref_merged["consistency_status"] == "INCONSISTENT_cross_population").to_numpy().astype(int)
            s = 1.0 - ref_merged["validated_match_fraction"].to_numpy()
            n_pos = int(y.sum()); n_neg = int(len(y) - n_pos)
            if n_pos and n_neg:
                au = roc_auc_score(y, s); ap = average_precision_score(y, s)
                print(f"  {sample:<10} {'refined (sequence-vote)':<25} {n_pos:>6,} {n_neg:>6,} {au:>8.4f} {ap:>8.4f}")
            else:
                print(f"  {sample:<10} refined: {n_pos=}, {n_neg=}  insufficient class balance")
