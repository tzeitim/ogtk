# %% [markdown]
# # 08 — Per-intBC validated reference (preserves bona-fide biology)
#
# The earlier validated reference (06) used a `canonical_fraction == 1.0`
# filter, which rejects any UMI whose reads include path-skip transitions —
# even if those skips are real biological resections at triplet hotspots
# (e.g. 4T1_11's fast-recording pegRNAs produce many real in-cell deletions
# that look identical to PCR chimeras at the per-UMI level).
#
# This script builds a **per-intBC** validated reference using
# **reproducibility within an intBC** as the discriminator:
#   - Real biological deletions are reproducible — many UMIs of the same
#     intBC show the same skip pattern (the cells with that integration
#     site share the genomic deletion).
#   - PCR chimeras through the same triplets are stochastic — random
#     scattering of skip patterns across UMIs and intBCs.
#
# Filter: keep `(intbc, start_meta, end_meta, consensus_seq)` entries
# supported by ≥ `MIN_UMIS_PER_ENTRY` UMIs in the same library. Includes
# both canonical-consecutive and reproducible skip transitions.

# %%
from pathlib import Path
import polars as pl

from analyses.bayes_chimera.chimera_scorer import (
    canonical_metas,
    filter_to_canonical,
)

NY_ROOT = Path("/archive/users/pedro/ny")
BG_OUT = Path("/archive/users/pedro/ny/bayes_chimera_bg")

CASSETTE_TYPE = "5mer"
BULK_SAMPLES = ["4T1_11", "F7_1_FACS", "Fpp4"]
MIN_UMIS_PER_ENTRY = 3


def scan_parsed_reads(sample: str) -> pl.LazyFrame | None:
    """Return a lazy scan of parsed_reads, trying .arrow first then .parquet."""
    arrow = NY_ROOT / sample / "parsed_reads.arrow"
    parquet = NY_ROOT / sample / "parsed_reads.parquet"
    if arrow.exists():
        return pl.scan_ipc(arrow)
    if parquet.exists():
        return pl.scan_parquet(parquet)
    return None


def assembled_path(sample: str) -> Path:
    primary = NY_ROOT / sample / "intermediate" / "assembled_debug.parquet"
    if primary.exists():
        return primary
    return NY_ROOT / sample / "pre_intbc_20260419_intermediate" / "assembled_debug.parquet"


# %% [markdown]
# ## Build per-(intbc, transition, consensus_seq) UMI counts per bulk

# %%
per_library_validated: list[pl.DataFrame] = []

for sample in BULK_SAMPLES:
    asm_p = assembled_path(sample)
    pr = scan_parsed_reads(sample)
    if not asm_p.exists() or pr is None:
        print(f"[skip] {sample}: missing inputs")
        continue
    print(f"[load] {sample}")

    pr = (
        pr
        .filter(pl.col("intbc_assigned").is_not_null())
        .select(["sbc", "umi", "intbc_assigned"])
        .unique(subset=["sbc", "umi"], keep="first")
    )
    asm = filter_to_canonical(pl.scan_parquet(asm_p), CASSETTE_TYPE).select(
        ["sbc", "umi", "start_meta", "end_meta", "consensus_seq"]
    )

    enriched = asm.join(pr, on=["sbc", "umi"], how="inner").rename(
        {"intbc_assigned": "intbc"}
    )
    n_umi_intbc = (
        enriched.select(["sbc", "umi", "intbc"]).unique().select(pl.len()).collect().item()
    )
    print(f"  {n_umi_intbc:,} (umi, intbc) pairs after join")

    # Per (intbc, transition, consensus_seq), count distinct UMIs supporting it.
    counts = (
        enriched
        .group_by(["intbc", "start_meta", "end_meta", "consensus_seq"])
        .agg(pl.col("umi").n_unique().alias("n_umis"))
        .collect()
    )
    print(f"  {counts.height:,} distinct (intbc, transition, consensus) entries")

    # Apply reproducibility threshold.
    validated = counts.filter(pl.col("n_umis") >= MIN_UMIS_PER_ENTRY).with_columns(
        pl.lit(sample).alias("source_library")
    )
    n_pass = validated.height
    print(f"  {n_pass:,} entries pass ≥ {MIN_UMIS_PER_ENTRY} UMIs ({100*n_pass/max(counts.height,1):.1f}%)")
    per_library_validated.append(validated)


combined = pl.concat(per_library_validated, how="vertical_relaxed")
print(f"\n[combined] {combined.height:,} rows across all bulks")

# Aggregate across libraries: collapse to one row per
# (intbc, start_meta, end_meta, consensus_seq) with the max UMI count
# observed in any library that validates it.
combined_dedup = (
    combined
    .group_by(["intbc", "start_meta", "end_meta", "consensus_seq"])
    .agg(
        pl.col("n_umis").max().alias("n_umis_max"),
        pl.col("n_umis").sum().alias("n_umis_total"),
        pl.col("source_library").unique().alias("validating_libraries"),
    )
)
print(f"[combined-dedup] {combined_dedup.height:,} unique (intbc, transition, consensus) validated entries")

# %% [markdown]
# ## Diagnostics: canonical vs skip composition of validated entries

# %%
import polars as pl
canon_consec = {
    ("_CASSETTE_START_", "META01"),
    ("META01", "META02"),
    ("META02", "META03"),
    ("META03", "META04"),
    ("META04", "_CASSETTE_END_"),
}

with_kind = combined_dedup.with_columns(
    pl.struct(["start_meta", "end_meta"]).map_elements(
        lambda s: (s["start_meta"], s["end_meta"]) in canon_consec, return_dtype=pl.Boolean
    ).alias("is_canonical_consec")
)

print("\n=== Validated entries by transition kind ===")
print(
    with_kind.group_by("is_canonical_consec")
    .agg(
        pl.len().alias("n_entries"),
        pl.col("n_umis_max").sum().alias("total_umi_support"),
    )
)

print("\n=== Top 10 path-skip transitions in the validated reference (likely real biology) ===")
print(
    with_kind.filter(~pl.col("is_canonical_consec"))
    .group_by(["start_meta", "end_meta"])
    .agg(
        pl.len().alias("n_entries"),
        pl.col("n_umis_max").sum().alias("umi_support"),
    )
    .sort("umi_support", descending=True)
    .head(10)
)

print("\n=== Per-source-library validated entry counts ===")
exploded = combined_dedup.explode("validating_libraries").rename({"validating_libraries": "library"})
print(exploded.group_by("library").agg(pl.len().alias("n_entries_validated")).sort("n_entries_validated", descending=True))

# %% [markdown]
# ## Persist per-intBC validated reference

# %%
out = BG_OUT / "validated_per_intbc"
out.mkdir(parents=True, exist_ok=True)
combined_dedup.write_parquet(out / "per_intbc_entries.parquet")
print(f"\nwrote {out}")
