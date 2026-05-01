# %% [markdown]
# # 09 — Score SCs against the per-intBC validated reference
#
# Per (cell, intBC) in scc_6_6 / s3_3c, computes:
#   - canonical_fraction (structural)
#   - validated_match_fraction (vmf, sequence-level intBC-aware)
#   - modal_chain_support (post-hoc chain consistency check)
#
# Loops over all CHAIN_STRATEGIES so we can compare which one delivers the
# best per-(cell, intBC) consensus. One output parquet per strategy.

# %%
from pathlib import Path
import polars as pl

from analyses.bayes_chimera.chimera_scorer import (
    canonical_path_transitions,
    aggregate_chain_per_cell_intbc,
    compute_modal_chain_support,
    CHAIN_STRATEGIES,
)

NY_ROOT = Path("/archive/users/pedro/ny")
BG_OUT = Path("/archive/users/pedro/ny/bayes_chimera_bg")
OUT = Path("/archive/users/pedro/ny/bayes_chimera_sc_per_intbc")
OUT.mkdir(parents=True, exist_ok=True)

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
# ## Load per-intBC validated reference (used by viterbi_with_prior + score join)

# %%
per_intbc_ref = pl.read_parquet(BG_OUT / "validated_per_intbc" / "per_intbc_entries.parquet")
print(f"Per-intBC validated reference: {per_intbc_ref.height:,} entries, "
      f"{per_intbc_ref['intbc'].n_unique():,} intBCs")

canon_consec = set(canonical_path_transitions(CASSETTE_TYPE))


# %% [markdown]
# ## Score helper

# %%
def score_pairs(cons: pl.DataFrame, ref: pl.DataFrame) -> pl.DataFrame:
    canon_set = canon_consec
    marked = cons.with_columns(
        pl.struct(["start_meta", "end_meta"]).map_elements(
            lambda s: (s["start_meta"], s["end_meta"]) in canon_set,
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


# %% [markdown]
# ## Loop: each (sample, strategy) → one parquet

# %%
for sample in SC_SAMPLES:
    pr = scan_parsed_reads(sample)
    asm_p = NY_ROOT / sample / "intermediate" / "assembled_debug.parquet"
    if pr is None or not asm_p.exists():
        print(f"[skip] {sample}: missing inputs")
        continue
    asm = pl.scan_parquet(asm_p)

    # Per-UMI chain support is strategy-independent; compute once per sample.
    chain_support = compute_modal_chain_support(asm, pr, CASSETTE_TYPE).collect()

    for strategy in CHAIN_STRATEGIES:
        print(f"[{sample} | {strategy}] aggregating + scoring")
        try:
            cons = aggregate_chain_per_cell_intbc(
                pr, asm, CASSETTE_TYPE,
                strategy=strategy,
                bulk_reference_df=per_intbc_ref if strategy == "viterbi_with_prior" else None,
            )
        except Exception as e:
            print(f"  FAILED: {e!r}")
            continue
        scored = score_pairs(cons, per_intbc_ref)
        scored = scored.join(
            chain_support.select(["cbc", "intbc", "n_umis", "n_umis_matching_modal", "modal_chain_support"]),
            on=["cbc", "intbc"], how="left",
        ).with_columns(
            pl.col("modal_chain_support").fill_null(1.0),
            pl.col("n_umis").fill_null(0),
            pl.col("n_umis_matching_modal").fill_null(0),
            pl.lit(strategy).alias("strategy"),
        )
        out_path = OUT / f"{sample}__{strategy}__per_intbc_scored.parquet"
        scored.write_parquet(out_path)
        print(f"  wrote {out_path.name}  (n_pairs = {scored.height:,})")
