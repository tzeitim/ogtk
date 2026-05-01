# %% [markdown]
# # 02 — Score SC libraries against bulk-derived backgrounds
#
# Loads `intermediate/assembled_debug.parquet` for `scc_6_6` and `s3_3c`,
# filters to canonical 5mer transitions, and scores each UMI under the
# self-supervised, per-bulk, and combined-bulk backgrounds. Reports the
# quality-gradient diagnostic (scc_6_6 should look worse than s3_3c under any
# cross-library mode).
#
# Requires `01_fit_background.py` to have populated `bayes_chimera_bg/`.

# %%
from pathlib import Path
import polars as pl

from analyses.bayes_chimera.chimera_scorer import (
    filter_to_canonical,
    fit_per_position_frequencies,
    fit_joint_patterns,
    score_stage1,
    score_stage2_uchime,
    combine_chimera_score,
)

NY_ROOT = Path("/archive/users/pedro/ny")
BG_OUT = Path("/archive/users/pedro/ny/bayes_chimera_bg")
SCORES_OUT = Path("/archive/users/pedro/ny/bayes_chimera_scores")
SCORES_OUT.mkdir(parents=True, exist_ok=True)

CASSETTE_TYPE = "5mer"
SC_SAMPLES = ["scc_6_6", "s3_3c"]
BULK_BACKGROUND_KEYS = [
    "per_library/4T1_11",
    "per_library/F7_1_FACS",
    "per_library/Fpp4",
    "combined",
]


def assembled_path(sample: str) -> Path:
    primary = NY_ROOT / sample / "intermediate" / "assembled_debug.parquet"
    if primary.exists():
        return primary
    snapshot = NY_ROOT / sample / "pre_intbc_20260419_intermediate" / "assembled_debug.parquet"
    return snapshot if snapshot.exists() else primary


# %% [markdown]
# ## Load + filter SC samples

# %%
sc_consensus: dict[str, pl.DataFrame] = {}

for sample in SC_SAMPLES:
    p = assembled_path(sample)
    print(f"[load] {sample}: {p}")
    asm = pl.scan_parquet(p)
    cons = filter_to_canonical(asm, CASSETTE_TYPE).select(
        ["sbc", "umi", "start_meta", "end_meta", "consensus_seq"]
    ).collect()
    sc_consensus[sample] = cons
    print(f"  rows: {cons.height:,} ({cons['umi'].n_unique():,} UMIs)")

# %% [markdown]
# ## Load canonical transitions from 01

# %%
trans_df = pl.read_parquet(BG_OUT / "transitions.parquet")
transitions: list[tuple[str, str]] = list(zip(trans_df["start_meta"].to_list(), trans_df["end_meta"].to_list()))
print(f"Loaded {len(transitions)} canonical transitions from 01")

# %% [markdown]
# ## Self-supervised backgrounds (one per SC library)

# %%
sc_self_freqs: dict[str, pl.DataFrame] = {}
sc_self_joint: dict[str, pl.DataFrame] = {}
for sample, cons in sc_consensus.items():
    sc_self_freqs[sample] = fit_per_position_frequencies(cons)
    sc_self_joint[sample] = fit_joint_patterns(cons, transitions, top_k=10000)


# %% [markdown]
# ## Score under all modes

# %%
def score_mode(sample: str, bg_key: str) -> pl.DataFrame:
    if bg_key == "self":
        per_pos = sc_self_freqs[sample]
        joint = sc_self_joint[sample]
    else:
        per_pos = pl.read_parquet(BG_OUT / bg_key / "per_position.parquet")
        joint = pl.read_parquet(BG_OUT / bg_key / "joint_patterns.parquet")

    cons = sc_consensus[sample]
    s1 = score_stage1(cons, per_pos)
    s2 = score_stage2_uchime(cons, joint, transitions)
    return combine_chimera_score(s1, s2).with_columns(
        pl.lit(sample).alias("sample"),
        pl.lit(bg_key).alias("bg_mode"),
    )


all_modes = ["self"] + BULK_BACKGROUND_KEYS
scores_parts: list[pl.DataFrame] = []
for sample in SC_SAMPLES:
    for mode in all_modes:
        try:
            print(f"[score] {sample} <- {mode}")
            scores_parts.append(score_mode(sample, mode))
        except FileNotFoundError as e:
            print(f"  [skip] {e}")

scores_df = pl.concat(scores_parts, how="vertical_relaxed") if scores_parts else pl.DataFrame()
print(f"\nscored {scores_df.height:,} (sample, mode, UMI) rows")

# %% [markdown]
# ## Quality-gradient diagnostic
#
# A working chimera scorer should report a higher mean `p_chimera` for
# `scc_6_6` than for `s3_3c` under any cross-library background.

# %%
print("\n=== Mean p_chimera by sample × bg_mode ===")
print(
    scores_df.group_by(["bg_mode", "sample"])
    .agg(
        pl.col("p_chimera").mean().alias("mean_p_chimera"),
        pl.len().alias("n_umis"),
    )
    .sort(["bg_mode", "sample"])
)

print("\n=== Stage routing fractions (combined-bulk, per sample) ===")
print(
    scores_df.filter(pl.col("bg_mode") == "combined")
    .group_by(["sample", "stage_used"])
    .agg(pl.len().alias("n_umis"))
    .sort(["sample", "stage_used"])
)

# %% [markdown]
# ## Persist scored UMIs

# %%
for (sample, mode), part in scores_df.group_by(["sample", "bg_mode"]):
    out = SCORES_OUT / f"{sample}__{str(mode).replace('/', '_')}.parquet"
    part.write_parquet(out)
    print(f"wrote {out}")
