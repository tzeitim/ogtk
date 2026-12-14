"""Test the user's hypothesis: aggregate reads at (cell, intBC) level instead of
(sbc, umi). For each pair, ask whether ANY read across ALL its UMIs passes the
structural checks. Compare per-pair recovery vs current per-UMI strategy.
"""
import polars as pl
from pathlib import Path
import numpy as np

WD = Path("/home/gruengroup/pedro/projects/lt/workdir/20260202_pe/s3_3c")
METAS_CSV = "/home/gruengroup/pedro/src/ogtk/ogtk/ltr/fracture/extensions/PEtracer_metas_flanks.csv"

START_ANCHOR = "GCAGCCGACTCCAGC"
END_ANCHOR = "CTGCTCACCTAT"
MIN_CASSETTE_LEN = 600
MAX_CASSETTE_LEN = 1200

# Universe: pairs surviving bayes_chimera vmf >= 0.3
scores = pl.read_parquet(WD / "bayes_chimera_scores.parquet")
surviving_pairs = scores.filter(pl.col("validated_match_fraction") >= 0.3).select(["cbc", "intbc"])
print(f"(Cell, intBC) pairs after vmf>=0.3: {surviving_pairs.height} across {surviving_pairs['cbc'].n_unique()} cells")

# Refined intBC per (cbc, umi)
refined = pl.read_parquet(WD / "intermediate/intbc_assigned_refined.parquet")
refined = refined.filter(pl.col("intbc_refined").is_not_null()).select(["cbc", "umi", "intbc_refined"])
print(f"UMIs with refined intBC: {refined.height}")

# Get all reads from cells in the surviving pairs
# Need: (sbc, umi) -> (cbc, intbc_refined) mapping
# Then filter reads where (cbc, intbc_refined) is in surviving_pairs
print("Building (sbc, umi) -> (cbc, intbc_refined) map ...", flush=True)
pr_keys = (
    pl.scan_ipc(WD / "parsed_reads.arrow")
    .filter(pl.col("valid_umi") == True)
    .select(["sbc", "umi", "cbc"])
    .unique(subset=["sbc", "umi"], keep="first")
    .collect()
)
key_map = pr_keys.join(refined, on=["cbc", "umi"], how="inner")
key_map = key_map.join(
    surviving_pairs.rename({"intbc": "intbc_refined"}),
    on=["cbc", "intbc_refined"], how="inner"
)
print(f"(sbc, umi) keys for vmf-surviving pairs: {key_map.height}")

# Load reads for these UMIs and apply checks
print("Computing per-read checks for all reads in vmf-surviving pairs ...", flush=True)
reads = (
    pl.scan_ipc(WD / "parsed_reads.arrow")
    .filter(pl.col("valid_umi") == True)
    .join(key_map.lazy().select(["sbc", "umi", "cbc", "intbc_refined"]), on=["sbc", "umi"], how="inner")
    .select(["cbc", "intbc_refined", "sbc", "umi", "r2_seq", "intbc"])
    .with_columns(
        pl.col("r2_seq")
            .str.replace(f'^.*{START_ANCHOR}', START_ANCHOR)
            .str.replace(f'{END_ANCHOR}.*$', END_ANCHOR)
            .alias("_cassette")
    )
    .with_columns(
        (pl.col("_cassette").str.contains(START_ANCHOR, literal=True) &
         pl.col("_cassette").str.contains(END_ANCHOR, literal=True)).alias("_has_anchors"),
        pl.col("_cassette").str.len_chars().alias("_clen"),
    )
    .with_columns(
        (pl.col("_has_anchors") &
         (pl.col("_clen") >= MIN_CASSETTE_LEN) &
         (pl.col("_clen") <= MAX_CASSETTE_LEN)).alias("_pass_anchors_len"),
    )
    .with_columns(
        (pl.col("_pass_anchors_len") &
         pl.col("intbc").is_not_null() &
         (pl.col("intbc") == pl.col("intbc_refined"))).alias("_pass_anchors_len_intbc"),
    )
)

# Apply META checks
metas = pl.read_csv(METAS_CSV)
meta_only = metas.filter(pl.col("kind") == "META") if "kind" in metas.columns else metas
meta_names = meta_only["feature"].to_list()
meta_seqs = dict(zip(meta_only["feature"], meta_only["seq"]))
count_exprs = [pl.col("_cassette").str.count_matches(pl.lit(meta_seqs[n])).alias(f"_n_{n}") for n in meta_names]
reads = reads.with_columns(count_exprs)
aberrant = pl.any_horizontal([pl.col(f"_n_{n}") > 1 for n in meta_names])
n_present = pl.sum_horizontal([(pl.col(f"_n_{n}") >= 1).cast(pl.UInt32) for n in meta_names])
reads = reads.with_columns(aberrant.alias("_aberrant"), n_present.alias("_n_metas"))
reads = reads.with_columns(
    (pl.col("_pass_anchors_len_intbc") & ~pl.col("_aberrant") & (pl.col("_n_metas") >= 1)).alias("_pass_all_simple"),
)

# Per-UMI aggregation (current approach)
print("Aggregating per (sbc, umi) [current strategy] ...", flush=True)
per_umi = (
    reads
    .group_by(["cbc", "intbc_refined", "sbc", "umi"])
    .agg(
        pl.col("_pass_all_simple").any().alias("any_pass"),
        pl.col("_clen").filter(pl.col("_pass_all_simple")).max().alias("max_pass_clen"),
    )
    .collect()
)
print(f"per_umi: {per_umi.height} UMIs in vmf-surviving pairs")

# Per-pair aggregation (proposed approach)
print("Aggregating per (cbc, intbc_refined) [proposed strategy] ...", flush=True)
per_pair = (
    reads
    .group_by(["cbc", "intbc_refined"])
    .agg(
        pl.struct(["sbc", "umi"]).n_unique().alias("n_umis"),
        pl.len().alias("n_reads_total"),
        pl.col("_has_anchors").any().alias("any_anchors"),
        pl.col("_pass_anchors_len").any().alias("any_pass_anchors_len"),
        pl.col("_pass_all_simple").any().alias("any_pass_all_simple"),
        pl.col("_clen").filter(pl.col("_pass_all_simple")).max().alias("max_pass_clen"),
        pl.col("r2_seq").str.len_chars().max().alias("max_read_len_any"),
    )
    .collect()
)
print(f"per_pair: {per_pair.height} (cell, intBC) pairs in universe")
print()

# Compare pair-level recovery
print("=" * 100)
print("RECOVERY: how many (cell, intBC) pairs would be supported by ≥1 valid representative read")
print("=" * 100)
n_total_pairs = per_pair.height

# Current (per-UMI) — a pair is "covered" if at least ONE of its UMIs has a passing read
pair_via_umi = (
    per_umi
    .group_by(["cbc", "intbc_refined"])
    .agg(pl.col("any_pass").any().alias("via_umi"))
)
# (Same as per_pair.any_pass_all_simple — sanity check)
joined = per_pair.join(pair_via_umi, on=["cbc", "intbc_refined"], how="left")
n_via_umi = joined.filter(pl.col("via_umi") == True).height
n_via_pair = joined.filter(pl.col("any_pass_all_simple") == True).height
print(f"Pairs in vmf-survivor universe:                     {n_total_pairs:>7d}")
print(f"Pairs where ≥1 UMI has ≥1 fully-valid read (=now):  {n_via_umi:>7d} ({n_via_umi/n_total_pairs*100:5.1f}%)")
print(f"Pairs where ≥1 read across all UMIs is fully valid: {n_via_pair:>7d} ({n_via_pair/n_total_pairs*100:5.1f}%)")
print(f"  (logically these must be equal — each is 'is there ≥1 valid read in this pair')")
print()

# But the relevant comparison is: what's currently in the tree (after Seq>=500 in plug_cassiopeia)?
# That's 7,322 pairs. The proposed approach would give us up to {n_via_pair} pairs.
print(f"Currently in tree-input character matrix:               7,322 pairs ({7322/n_total_pairs*100:5.1f}% of vmf-survivors)")
print(f"Proposed best-read-per-pair approach (upper bound):     {n_via_pair:>7d} pairs ({n_via_pair/n_total_pairs*100:5.1f}% of vmf-survivors)")
print(f"Potential gain:                                         {n_via_pair - 7322:>+7d} pairs ({(n_via_pair-7322)/7322*100:+.1f}%)")
print()

# Why does pair-level differ from current? Because current uses min_molecule_len=500
# AFTER per-UMI consensus, while pair-level picks raw read directly.
# Let's also relax the structural-validity assumption: pairs that have ≥1 read
# with anchors at all (regardless of length window).

n_with_anchors = per_pair.filter(pl.col("any_anchors")).height
n_with_anchors_len = per_pair.filter(pl.col("any_pass_anchors_len")).height
print()
print("Looser bounds (in case some structural checks are too strict):")
print(f"  pairs with ≥1 read containing both cassette anchors:                    {n_with_anchors:>7d} ({n_with_anchors/n_total_pairs*100:5.1f}%)")
print(f"  pairs with ≥1 read with anchors AND length in [600,1200]:               {n_with_anchors_len:>7d} ({n_with_anchors_len/n_total_pairs*100:5.1f}%)")
print(f"  pairs with ≥1 fully-valid read (anchors+length+intbc+meta):             {n_via_pair:>7d} ({n_via_pair/n_total_pairs*100:5.1f}%)")

# Distribution of n_umis per pair — does the recovery come from multi-UMI pairs?
print()
print("Pair recovery as a function of UMI count per pair:")
print("-" * 80)
print(f"{'n_umis_per_pair':>15s} {'pairs_total':>11s} {'pairs_recovered':>15s} {'recovery_pct':>12s}")
for n in [1, 2, 3, 4, "5+"]:
    if n == "5+":
        sub = per_pair.filter(pl.col("n_umis") >= 5)
    else:
        sub = per_pair.filter(pl.col("n_umis") == n)
    total = sub.height
    rec = sub.filter(pl.col("any_pass_all_simple")).height
    pct = rec/total*100 if total > 0 else 0
    print(f"{str(n):>15s} {total:>11d} {rec:>15d} {pct:>11.1f}%")
print()

# What's the "current" granularity for these 1-UMI pairs vs multi-UMI pairs?
# Specifically: for pairs with multiple UMIs, are we losing them because EACH
# UMI looks chimeric individually, but pooled they have ≥1 good read?
print("Of pairs with multiple UMIs (≥2), how many would gain at the pair level?")
multi = per_pair.filter(pl.col("n_umis") >= 2)
n_multi = multi.height
multi_recovered = multi.filter(pl.col("any_pass_all_simple")).height
print(f"  multi-UMI pairs: {n_multi}")
print(f"  recovered by pair-level: {multi_recovered} ({multi_recovered/n_multi*100:.1f}%)")
print()

# Per-cell impact: for each cell, how many intBCs are recovered?
print("=" * 100)
print("PER-CELL INTBC COUNT — current tree input (best estimate from filters) vs proposed")
print("=" * 100)
recovered_pairs = per_pair.filter(pl.col("any_pass_all_simple"))
per_cell_recovered = recovered_pairs.group_by("cbc").agg(pl.col("intbc_refined").n_unique().alias("n_intbc"))
arr = per_cell_recovered["n_intbc"].to_numpy()
print(f"Cells with ≥1 recovered pair (proposed): {len(arr)}")
print(f"  intBC per cell distribution:  median={int(np.median(arr))}, p75={int(np.percentile(arr,75))}, p90={int(np.percentile(arr,90))}, p95={int(np.percentile(arr,95))}, max={int(arr.max())}")
print(f"  cells with ≥2 intBCs:  {(arr >= 2).sum()} ({(arr >= 2).mean()*100:.1f}%)")
print(f"  cells with ≥3 intBCs:  {(arr >= 3).sum()} ({(arr >= 3).mean()*100:.1f}%)")
print(f"  cells with ≥5 intBCs:  {(arr >= 5).sum()} ({(arr >= 5).mean()*100:.1f}%)")
print()
print("(Compare to current tree: 5,821 cells, median 1 intBC, ~21% of cells have ≥2 intBCs)")
