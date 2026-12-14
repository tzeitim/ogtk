"""For each UMI, replay the longest-read selection checks and see which check
rejects the most candidate reads. Skips Check 3 (segment agreement) — by
elimination, if A-E let many short-contig UMIs through, Check 3 is the
gatekeeper.
"""
import polars as pl
from pathlib import Path

WD = Path("/home/gruengroup/pedro/projects/lt/workdir/20260202_pe/s3_3c")
METAS_CSV = "/home/gruengroup/pedro/src/ogtk/ogtk/ltr/fracture/extensions/PEtracer_metas_flanks.csv"

# From config / defaults
START_ANCHOR = "GCAGCCGACTCCAGC"
END_ANCHOR = "CTGCTCACCTAT"
MIN_CASSETTE_LEN = 600
MAX_CASSETTE_LEN = 1200
MIN_METAS_PRESENT = 1

# Load METAs
metas = pl.read_csv(METAS_CSV)
meta_only = metas.filter(pl.col("kind") == "META") if "kind" in metas.columns else metas
meta_names = meta_only["feature"].to_list()
meta_seqs = dict(zip(meta_only["feature"], meta_only["seq"]))
print(f"Loaded {len(meta_names)} METAs from {METAS_CSV}")

# Categorize chimera survivors
contigs = pl.read_ipc(WD / "contigs_segmented_filtered_valid.arrow", columns=["sbc", "umi", "length"])
contigs = contigs.with_columns(
    pl.when(pl.col("length") >= 500).then(pl.lit("long")).otherwise(pl.lit("short")).alias("contig_cat")
)
print(f"Survivors: {contigs.height} (long: {(contigs['contig_cat'] == 'long').sum()}, short: {(contigs['contig_cat'] == 'short').sum()})")

# Load refined intBC (per cbc, umi)
refined = pl.read_parquet(WD / "intermediate/intbc_assigned_refined.parquet")
print(f"Refined intBC entries: {refined.height} (cols: {refined.columns})")

# Map (sbc, umi) -> cbc -> intbc_refined
print("Loading sbc->cbc map ...", flush=True)
sbc_umi_to_cbc = (
    pl.scan_ipc(WD / "parsed_reads.arrow")
    .filter(pl.col("valid_umi") == True)
    .select(["sbc", "umi", "cbc"])
    .unique(subset=["sbc", "umi"], keep="first")
    .collect()
)
sbc_umi_refined = sbc_umi_to_cbc.join(
    refined.filter(pl.col("intbc_refined").is_not_null()).select(["cbc", "umi", "intbc_refined"]),
    on=["cbc", "umi"], how="left"
)
print(f"  with intbc_refined: {sbc_umi_refined.filter(pl.col('intbc_refined').is_not_null()).height}/{sbc_umi_refined.height}")

# Load reads for survivors only
print("Filtering parsed_reads to survivors and computing checks ...", flush=True)
survivor_keys = contigs.select(["sbc", "umi"]).lazy()
sbc_umi_refined_lf = sbc_umi_refined.lazy().select(["sbc", "umi", "intbc_refined"])

reads = (
    pl.scan_ipc(WD / "parsed_reads.arrow")
    .filter(pl.col("valid_umi") == True)
    .join(survivor_keys, on=["sbc", "umi"], how="inner")
    .join(sbc_umi_refined_lf, on=["sbc", "umi"], how="left")
    .select(["sbc", "umi", "r2_seq", "intbc", "intbc_refined"])
)

# Trim cassette via the same regex the function uses
reads = reads.with_columns(
    pl.col("r2_seq")
        .str.replace(f'^.*{START_ANCHOR}', START_ANCHOR)
        .str.replace(f'{END_ANCHOR}.*$', END_ANCHOR)
        .alias("_cassette")
)

# Check A: anchors present
reads = reads.with_columns(
    (pl.col("_cassette").str.contains(START_ANCHOR, literal=True) &
     pl.col("_cassette").str.contains(END_ANCHOR, literal=True)).alias("pass_A_anchors")
)

# Check B: cassette length in range
reads = reads.with_columns(pl.col("_cassette").str.len_chars().alias("_clen"))
reads = reads.with_columns(
    (pl.col("pass_A_anchors") &
     (pl.col("_clen") >= MIN_CASSETTE_LEN) &
     (pl.col("_clen") <= MAX_CASSETTE_LEN)).alias("pass_AB_anchors_len")
)

# Check C: intbc_refined non-null AND read.intbc == intbc_refined
reads = reads.with_columns(
    (pl.col("pass_AB_anchors_len") &
     pl.col("intbc").is_not_null() &
     pl.col("intbc_refined").is_not_null() &
     (pl.col("intbc") == pl.col("intbc_refined"))).alias("pass_ABC_intbc_match")
)

# Check D + E: META consistency
count_exprs = [
    pl.col("_cassette").str.count_matches(pl.lit(meta_seqs[name])).alias(f"_n_{name}")
    for name in meta_names
]
reads = reads.with_columns(count_exprs)
aberrant_expr = pl.any_horizontal([pl.col(f"_n_{n}") > 1 for n in meta_names])
n_present_expr = pl.sum_horizontal([(pl.col(f"_n_{n}") >= 1).cast(pl.UInt32) for n in meta_names])
reads = reads.with_columns(
    aberrant_expr.alias("_aberrant"),
    n_present_expr.alias("_n_metas"),
)
reads = reads.with_columns(
    (pl.col("pass_ABC_intbc_match") & ~pl.col("_aberrant")).alias("pass_ABCD_no_meta_dup"),
    (pl.col("pass_ABC_intbc_match") & ~pl.col("_aberrant") & (pl.col("_n_metas") >= MIN_METAS_PRESENT)).alias("pass_ABCDE_meta_present")
)

# Aggregate per UMI: did ANY read pass each cumulative stage?
print("Aggregating per UMI ...", flush=True)
per_umi = (
    reads
    .group_by(["sbc", "umi"])
    .agg(
        pl.len().alias("n_reads"),
        pl.col("pass_A_anchors").any().alias("any_A"),
        pl.col("pass_AB_anchors_len").any().alias("any_AB"),
        pl.col("pass_ABC_intbc_match").any().alias("any_ABC"),
        pl.col("pass_ABCD_no_meta_dup").any().alias("any_ABCD"),
        pl.col("pass_ABCDE_meta_present").any().alias("any_ABCDE"),
        # Side info: max read len overall (for context)
        pl.col("r2_seq").str.len_chars().max().alias("max_read_len"),
    )
    .collect()
)
print(f"per_umi: {per_umi.height} UMIs")

joined = contigs.join(per_umi, on=["sbc", "umi"], how="inner")
print(f"joined with contigs: {joined.height} UMIs")
# UMIs in chimera output but missing from per_umi (e.g., because intbc_refined is null and Check C strict)
missing = contigs.height - joined.height
print(f"  missing: {missing} UMIs (no reads passed valid_umi filter or were dropped)")

# Tally
print()
print("=" * 100)
print(f"FRACTION OF UMIs WITH ≥1 READ PASSING EACH CUMULATIVE STAGE  (sample: s3_3c)")
print("=" * 100)
print(f"{'STAGE':40s} {'LONG_n':>8s} {'LONG_%':>7s} {'SHORT_n':>8s} {'SHORT_%':>7s}")
print("-" * 100)
n_long = (joined["contig_cat"] == "long").sum()
n_short = (joined["contig_cat"] == "short").sum()

stages = [
    ("any_A    (anchors found)",                  "any_A"),
    ("any_AB   (+ length in [600,1200])",         "any_AB"),
    ("any_ABC  (+ intbc == intbc_refined)",       "any_ABC"),
    ("any_ABCD (+ no META appears > 1 time)",     "any_ABCD"),
    ("any_ABCDE(+ ≥1 distinct META present)",     "any_ABCDE"),
]
for label, col in stages:
    long_pass = joined.filter((pl.col("contig_cat") == "long") & pl.col(col)).height
    short_pass = joined.filter((pl.col("contig_cat") == "short") & pl.col(col)).height
    print(f"{label:40s} {long_pass:>8d} {long_pass/n_long*100:>6.1f}% {short_pass:>8d} {short_pass/n_short*100:>6.1f}%")
print("=" * 100)
print()

# Drop-off attribution: at which step does each SHORT-contig UMI first lose ALL its reads?
print("DROP-OFF: at which check does each SHORT-contig UMI lose its last surviving read?")
print("-" * 100)
short_only = joined.filter(pl.col("contig_cat") == "short")
# A UMI "fails at stage X" if it passes all prior stages but not X
# i.e., the first False across [any_A, any_AB, any_ABC, any_ABCD, any_ABCDE]
# Or it passes all 5 (then must be Check 3 that rejected, OR we're looking at long-contig UMIs incorrectly here)
attrib = short_only.with_columns(
    pl.when(~pl.col("any_A")).then(pl.lit("A_anchors"))
    .when(~pl.col("any_AB")).then(pl.lit("B_length"))
    .when(~pl.col("any_ABC")).then(pl.lit("C_intbc_match"))
    .when(~pl.col("any_ABCD")).then(pl.lit("D_meta_dup"))
    .when(~pl.col("any_ABCDE")).then(pl.lit("E_meta_present"))
    .otherwise(pl.lit("F_check3_segment_agreement (by elimination)")).alias("first_fail")
)
counts = attrib.group_by("first_fail").agg(pl.len().alias("n")).sort("n", descending=True)
total = short_only.height
for row in counts.iter_rows(named=True):
    print(f"  {row['first_fail']:50s} {row['n']:>7d} ({row['n']/total*100:5.1f}%)")
print(f"  {'TOTAL SHORT-contig UMIs':50s} {total:>7d}")
print()

# Among UMIs that pass A-E (passed all simple checks), what's the distribution of contig length?
print("Among UMIs with ANY read passing A-E (i.e., the gatekeeper is Check 3):")
gate3 = joined.filter(pl.col("any_ABCDE"))
print(f"  count: {gate3.height} ({gate3.height/joined.height*100:.1f}% of all survivors)")
g3_long = (gate3["contig_cat"] == "long").sum()
g3_short = (gate3["contig_cat"] == "short").sum()
print(f"  long-contig: {g3_long} ({g3_long/gate3.height*100:.1f}%)")
print(f"  short-contig: {g3_short} ({g3_short/gate3.height*100:.1f}%)")
print()
print("These short-contig UMIs that passed A-E → MUST have been rejected by Check 3 (segment agreement).")
print("Their max_read_len:")
import numpy as np
g3s = gate3.filter(pl.col("contig_cat") == "short")
mx = g3s["max_read_len"].to_numpy()
print(f"  median={np.median(mx):.0f}, p25={np.percentile(mx,25):.0f}, p75={np.percentile(mx,75):.0f}")
