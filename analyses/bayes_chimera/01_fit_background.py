# %% [markdown]
# # 01 — Fit chimera-detection background from bulk libraries
#
# Inputs: existing `intermediate/assembled_debug.parquet` per bulk sample.
# These are post-assembly per-UMI consensus segments — sequencing noise has
# already been resolved. Per-UMI consensus + filter to canonical 5mer
# transitions, then fit per-position frequencies and joint patterns over the
# bulk UMI population. Persists artefacts to `bayes_chimera_bg/`.

# %%
from pathlib import Path
import polars as pl

from analyses.bayes_chimera.chimera_scorer import (
    canonical_path_transitions,
    filter_to_canonical,
    fit_per_position_frequencies,
    fit_joint_patterns,
)

NY_ROOT = Path("/archive/users/pedro/ny")
BG_OUT = Path("/archive/users/pedro/ny/bayes_chimera_bg")
BG_OUT.mkdir(parents=True, exist_ok=True)

CASSETTE_TYPE = "5mer"
BULK_SAMPLES = ["4T1_11", "F7_1_FACS", "Fpp4"]


def assembled_path(sample: str) -> Path:
    primary = NY_ROOT / sample / "intermediate" / "assembled_debug.parquet"
    if primary.exists():
        return primary
    snapshot = NY_ROOT / sample / "pre_intbc_20260419_intermediate" / "assembled_debug.parquet"
    return snapshot if snapshot.exists() else primary


# %% [markdown]
# ## Canonical transition path

# %%
transitions = canonical_path_transitions(CASSETTE_TYPE)
print(f"Canonical {CASSETTE_TYPE} path ({len(transitions)} transitions):")
for t in transitions:
    print(f"  {t}")

# %% [markdown]
# ## Load and filter assembled consensuses per bulk sample

# %%
per_sample_consensus: dict[str, pl.DataFrame] = {}

for sample in BULK_SAMPLES:
    p = assembled_path(sample)
    if not p.exists():
        print(f"[skip] {sample}: {p} not found")
        continue
    print(f"[load] {sample}: {p}")
    asm = pl.scan_parquet(p)
    n_total = asm.select(pl.len()).collect().item()
    cons = filter_to_canonical(asm, CASSETTE_TYPE).select(
        ["sbc", "umi", "start_meta", "end_meta", "consensus_seq"]
    ).collect()
    n_dropped = n_total - cons.height
    print(f"  rows: {cons.height:,} (dropped {n_dropped:,} non-canonical = {100*n_dropped/n_total:.2f}%)")
    print(f"  distinct UMIs: {cons['umi'].n_unique():,}")
    per_sample_consensus[sample] = cons

# %% [markdown]
# ## Per-library backgrounds

# %%
per_library_freqs: dict[str, pl.DataFrame] = {}
per_library_joint: dict[str, pl.DataFrame] = {}

for sample, cons in per_sample_consensus.items():
    print(f"[fit] {sample} per-position")
    per_library_freqs[sample] = fit_per_position_frequencies(cons)
    print(f"  rows: {per_library_freqs[sample].height}")
    print(f"[fit] {sample} joint patterns")
    per_library_joint[sample] = fit_joint_patterns(cons, transitions, top_k=10000)
    print(f"  patterns: {per_library_joint[sample].height}")

# %% [markdown]
# ## Combined-bulk background (union of UMI consensuses)

# %%
combined_consensus = pl.concat(list(per_sample_consensus.values()), how="vertical_relaxed")
print(f"[combined] rows: {combined_consensus.height:,}")
print("[fit] combined per-position")
combined_freqs = fit_per_position_frequencies(combined_consensus)
print(f"  rows: {combined_freqs.height}")
print("[fit] combined joint patterns")
combined_joint = fit_joint_patterns(combined_consensus, transitions, top_k=10000)
print(f"  patterns: {combined_joint.height}")

# %% [markdown]
# ## Persist artefacts

# %%
for sample in per_library_freqs:
    out = BG_OUT / "per_library" / sample
    out.mkdir(parents=True, exist_ok=True)
    per_library_freqs[sample].write_parquet(out / "per_position.parquet")
    per_library_joint[sample].write_parquet(out / "joint_patterns.parquet")
    print(f"wrote {out}")

combined_dir = BG_OUT / "combined"
combined_dir.mkdir(parents=True, exist_ok=True)
combined_freqs.write_parquet(combined_dir / "per_position.parquet")
combined_joint.write_parquet(combined_dir / "joint_patterns.parquet")
print(f"wrote {combined_dir}")

# Persist the canonical transition order for 02 / 03 to reuse.
pl.DataFrame(
    {"start_meta": [t[0] for t in transitions], "end_meta": [t[1] for t in transitions]}
).write_parquet(BG_OUT / "transitions.parquet")
print(f"wrote {BG_OUT / 'transitions.parquet'}")

# %% [markdown]
# ## Diagnostics

# %%
print("\n=== Top 10 joint patterns (combined-bulk) ===")
print(combined_joint.head(10))

print("\n=== Per-transition #distinct consensus seqs (combined-bulk) ===")
print(
    combined_freqs.group_by(["start_meta", "end_meta"])
    .agg(pl.len().alias("n_distinct"), pl.col("count").sum().alias("n_umis"))
    .sort(["start_meta", "end_meta"])
)

print("\n=== UMI canonical-coverage histogram (combined-bulk) ===")
per_umi_cov = (
    combined_consensus
    .group_by(["sbc", "umi"])
    .agg(pl.len().alias("n_canon_transitions"))
)
print(per_umi_cov.group_by("n_canon_transitions").agg(pl.len().alias("n_umis")).sort("n_canon_transitions"))
