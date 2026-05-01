# %% [markdown]
# # 12 — Downstream impact of the chimera score
#
# Joins the per-(cell, intBC) chimera score (from 09) with the existing
# alleles table and emits two artefacts per SC sample:
#   1. A per-UMI annotation parquet (cellBC, UMI, intBC, vmf, canonical_frac,
#      chimera_flag) ready to be consumed by downstream filtering.
#   2. An impact summary: at increasing vmf-threshold filtering, how does the
#      number of UMIs, distinct intBCs per cell, and surviving cells under
#      cassiopeia's `min_umis_per_cell = 4` change?
#
# This is the bridge between the Phase A scoring layer and any downstream
# consumer that wants to use it (cassiopeia tree building, etc.).

# %%
from pathlib import Path
import polars as pl

NY_ROOT = Path("/archive/users/pedro/ny")
SCORE_OUT = NY_ROOT / "bayes_chimera_sc_per_intbc"
OUT = NY_ROOT / "bayes_chimera_per_umi_annotation"
OUT.mkdir(parents=True, exist_ok=True)

SC_SAMPLES = ["scc_6_6", "s3_3c"]
MIN_UMIS_PER_CELL = 4   # cassiopeia's standard cell-survival threshold
STRATEGY = "graph_max_weight"   # production default per the 09/10 comparison


# %% [markdown]
# ## Per-UMI annotation: join score onto alleles_pl

# %%
def annotate(sample: str) -> pl.DataFrame | None:
    score_path = SCORE_OUT / f"{sample}__{STRATEGY}__per_intbc_scored.parquet"
    alleles_path = NY_ROOT / sample / "alleles_pl.parquet"
    if not score_path.exists():
        print(f"[skip] {sample}: missing 09 score")
        return None
    if not alleles_path.exists():
        print(f"[skip] {sample}: missing alleles_pl")
        return None
    scores = pl.read_parquet(score_path).select([
        "cbc", "intbc",
        pl.col("total_reads").alias("pair_total_reads"),
        "canonical_fraction", "validated_match_fraction",
    ])
    alleles = pl.read_parquet(alleles_path).select(
        ["cellBC", "UMI", "intBC", "allele", "mod"]
    )
    annotated = (
        alleles
        .join(
            scores,
            left_on=["cellBC", "intBC"],
            right_on=["cbc", "intbc"],
            how="left",
        )
        .with_columns(
            pl.col("validated_match_fraction").fill_null(0.0),
            pl.col("canonical_fraction").fill_null(0.0),
            pl.col("pair_total_reads").fill_null(0),
        )
    )
    print(f"[{sample}] {annotated.height:,} alleles annotated, "
          f"{annotated['cellBC'].n_unique():,} cells, "
          f"{annotated['intBC'].n_unique():,} intBCs")
    return annotated


per_sample_annotated: dict[str, pl.DataFrame] = {}
for sample in SC_SAMPLES:
    a = annotate(sample)
    if a is not None:
        per_sample_annotated[sample] = a


# %% [markdown]
# ## Impact summary: cells surviving min_umis_per_cell at various thresholds

# %%
def impact_table(annotated: pl.DataFrame) -> pl.DataFrame:
    rows = []
    thresholds = [None, 0.1, 0.2, 0.3, 0.5, 0.7]
    n_total_alleles = annotated.height
    for T in thresholds:
        if T is None:
            kept = annotated
            label = "no_filter"
        else:
            kept = annotated.filter(pl.col("validated_match_fraction") >= T)
            label = f"vmf >= {T}"

        n_alleles = kept.height
        per_cell = kept.group_by("cellBC").agg(
            pl.len().alias("n_umis"),
            pl.col("intBC").n_unique().alias("n_intbcs"),
        )
        cells_pass = per_cell.filter(pl.col("n_umis") >= MIN_UMIS_PER_CELL).height
        intbcs_per_cell_med = per_cell.filter(pl.col("n_umis") >= MIN_UMIS_PER_CELL)["n_intbcs"].median()

        rows.append({
            "filter": label,
            "n_alleles_kept": n_alleles,
            "frac_alleles_kept": n_alleles / max(n_total_alleles, 1),
            "n_cells_passing_min4": cells_pass,
            "median_intbcs_per_passing_cell": intbcs_per_cell_med,
        })
    return pl.DataFrame(rows)


for sample, ann in per_sample_annotated.items():
    print(f"\n=== Downstream impact: {sample} ===")
    print(impact_table(ann))


# %% [markdown]
# ## Persist per-UMI annotation

# %%
for sample, ann in per_sample_annotated.items():
    out = OUT / f"{sample}__per_umi_annotation.parquet"
    ann.write_parquet(out)
    print(f"wrote {out}")
