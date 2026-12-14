# Plan: move fracture into its own repo (git@github.com:YosefLab/fracture.git)

Audit date: 2026-12-14, from host `togepi`, branch `bayes` at 875e855.

## 1. Audit results

### 1.1 Size
- `ogtk/ltr/fracture/`: ~14,600 lines of Python, plus CSV references
  (`extensions/PEtracer_metas*.csv`), `config.yml`, two `.tcss` files.
- Entry points in ogtk `pyproject.toml`: `fracture` and `fracture-tui`.
- No tests exist for fracture.

### 1.2 What fracture takes from ogtk (only `ogtk.utils`)
| ogtk module | Used items | Notes |
|---|---|---|
| `ogtk/utils/log.py` (176 lines) | `Rlogger`, `CustomLogger`, `call` | Used in 10 files. Imports pandas. |
| `ogtk/utils/general.py` | `fuzzy_match_str`, `sfind`, `tabulate_paired_10x_fastqs_rs` | The file imports `rogtk.rogtk` at top level. |
| `ogtk/utils/db.py` (1,214 lines) | `Xp` (base class of `FractureXp`), `run_dorado` | `Xp` brings `SystemConfig` and yaml/rich helpers. |

Nothing else in ogtk is imported. Other fixes needed after the move:
- 1 relative import that leaves the package:
  `extensions/cassiopeia_petracer.py:2192` (`from ...ltr.fracture.post.tree_qc`).
- 6 hard-coded module strings `"ogtk.ltr.fracture..."` (lazy imports in `cli.py`, etc.).
- Docs and README text that names `ogtk`.

Inside ogtk, only `ogtk/ltr/__init__.py` (`from . import fracture as fr`) and the
two entry points depend on fracture.

### 1.3 What fracture takes from rogtk (tzeitim/rogtk, v0.1.25, Rust + PyO3)
- Functions: `assemble_sequences`, `optimize_assembly`, `sweep_assembly_params`,
  `bams_to_arrow_ipc`, `bams_to_arrow_ipc_htslib_optimized`, `bams_to_parquet`,
  `merge_paired_fastqs` (through ogtk `general.py`).
- Polars namespaces registered by `import rogtk`: `.dna.reverse_complement`,
  `.dna.to_fasta`, `.dna.to_fastq`, `.kmer.explode_kmers`.
- rogtk is a general toolkit (BAM conversion, de Bruijn assembly, expressions),
  not fracture-only. It has 20 branches; many are old.

### 1.4 Third-party dependencies of fracture
- Core: polars, numpy, pandas (via log.py), matplotlib, seaborn, colorhash,
  upsetplot, scipy, pyaml, rich, rogtk.
- Optional, used only in some extensions/post tools: cassiopeia, treedata, pycea,
  convexml, networkx, scikit-learn, kneed, plotly, textual.

### 1.5 Scattered work in progress (WIP)
Update 2026-12-14: the togepi WIP is now committed on branch
`wip/2026-12-14-togepi` (5 commits on top of `bayes`) and pushed. wexac is still not audited.

| Where | What | Risk |
|---|---|---|
| ogtk working tree (`bayes`) | Not committed: `segmentation.py` (+418 lines), `core.py` (+116), `api_ext.py`, `types.py` | High: lost if not committed before the split. |
| ogtk working tree | Not committed: `ogtk/utils/sc.py` | Not fracture. Stays in ogtk. |
| ogtk `bayes` | 13 commits not pushed to `origin/bayes` | Medium. |
| ogtk untracked | `analyses/bayes_chimera/per_pair_2026_05_04/`, `docs/2026-05-04_per_pair_intbc_session.md`, `docs/slurm_plan.md`, two SVGs | Fracture-related notes and scripts. |
| ogtk `slurm` / `origin/slurm` | 1 commit: `docs/plans/slurm-support.md` | Docs only. |
| Other local ogtk branches | `fix/stitch`, `integrate/stitch-and-tree`, `refactor/intbc-extract`, `master` | Already in `bayes`. Nothing to save. |
| wexac sessions | **Not audited.** No SSH access from `togepi`. | Unknown. See step 0. |
| rogtk | Not cloned on `togepi`. Remote last push 2026-10-16. Local clones on wexac unknown. | Unknown. |

### 1.5b wexac audit (2026-12-14, from the wexac session)
Clones under `/home/projects/nyosef/pedro/src` (search of Collaboration* dirs incomplete):
| Clone | State | Action proposed |
|---|---|---|
| `src/ogtk` | `feat/pe_1mer_cassette`, 4 unpushed fracture commits (1mer cassette type, plug_cassiopeia raise, extension exit status, parse_contigs int_anchor2 strip); 33 behind `bayes` | Push branch |
| `src/ogtk` stash@{0} "docs fork" | api_ext/core/types: trim_with_anchors, lazy api_ext | Push as `wip/2026-12-14-wexac-stash-0` |
| `src/ogtk` stash@{1} | core.py per-UMI sub-index assembly hack | Push as `wip/2026-12-14-wexac-stash-1` |
| `src/ff/ogtk` | old master; only `/home/labs` to `/home/projects` path edits | Push as `wip/2026-12-14-wexac-ff-ogtk` |
| `src/rogtk` | at tag v0.1.22 (487d842); untracked `DYNAMIC_ANCHORS_TASK.md`; 6 permission-only stashes | Push note only |
| `src/rogtk-bam-improve` | worktree, 2 untracked benchmark scripts | Push scripts |
| `src/ff/rogtk` | clean | None |

All wexac fracture envs (cas11, cass, ogtkk) load one editable rogtk build that equals v0.1.22.

**rogtk source for the frozen copy: v0.1.25.** v0.1.22 to v0.1.25 changes only
`lib.rs`, `bam.rs`, `single_fastq.rs`: a compression option, a shared
`parse_compression` helper with bug fixes, a `fastq_to_parquet` limit fix, and the MIT license.
Fracture does not pass compression options, so results are the same; the
equivalence test (step 4.2) confirms it.

**Extra step before step 1:** merge `feat/pe_1mer_cassette` into an integration branch
on top of `wip/2026-12-14-togepi`, and decide stash-0 / stash-1 (keep or drop).
Run `git filter-repo` on that integration branch.

### 1.6 GitHub
- You are a `member` of yoseflab. Members can create public and private repos there.

## 2. Decisions (recommended)

1. **Copy, do not move.** ogtk keeps its own copy of fracture for now, so
   nothing breaks for ogtk users. Later, ogtk can drop it (step 6, optional).
2. **Keep history.** Build the new repo with `git filter-repo` from a fresh clone of ogtk,
   so `git log` and `git blame` of fracture files survive.
3. **Copy the three ogtk utils into fracture** (`fracture/utils/log.py`,
   `fracture/utils/xp.py`, `fracture/utils/general.py`), with only the used items.
   This removes the ogtk dependency. ogtk files stay unchanged.
4. **rogtk: copy the needed Rust code into fracture and freeze it.** You leave the
   Yosef lab and keep developing rogtk on your own. The fracture copy stays static;
   your rogtk evolves. Duplicate code is accepted. Details in step 2b.
5. **Layout:** mixed Rust + Python package built with maturin (the PyO3 build tool):
   `src/fracture/` (Python), `rust/` (Rust crate, compiled to `fracture._rs`), `uv` lock file.
   Core deps as required; extensions as extras: `[tree]` (cassiopeia, treedata,
   pycea, convexml, networkx), `[tui]` (textual), `[analysis]` (scikit-learn, kneed, plotly).
6. **Package name:** `fracture` (import name). Check PyPI before you publish; if the
   name is taken, use another distribution name (for example `fracture-lt`) and keep the import name.

## 3. Steps

### Step 0: Freeze and collect WIP (before anything else)
1. On `togepi`: commit the fracture WIP on `bayes` as atomic commits
   (segmentation, core, api_ext, types). Commit `sc.py` separately.
2. Decide which untracked analyses and docs go to the new repo (`analyses/`, `docs/`).
   Commit them in ogtk first, so filter-repo can carry them.
3. On each wexac session: run `git status`, `git stash list`, `git log origin/bayes..`
   in every ogtk and rogtk clone. Commit and push to a branch (for example
   `wip/wexac-<date>`). Send me the output and I add it to this audit.
4. Push `bayes` (13 commits) and the wexac branches to `origin`.
   (You push. I do not push.)
5. Tag the freeze point in ogtk: `pre-fracture-split`.

### Step 1: Build the new repo with history
```bash
git clone git@github.com:tzeitim/ogtk.git fracture-split && cd fracture-split
git checkout bayes
git filter-repo \
  --path ogtk/ltr/fracture/ \
  --path analyses/bayes_chimera/ \
  --path docs/plans/ --path docs/bayesian_assembly_plan.md \
  --path-rename ogtk/ltr/fracture/:src/fracture/
```
(Add or remove `--path` lines after step 0.2.) This rewrites only the clone, never
the ogtk repo.

### Step 2: Remove the ogtk dependency (one commit each)
1. Add `src/fracture/utils/{log,xp,general}.py` copied from ogtk at the freeze tag,
   with only the items in 1.2.
2. Replace `from ogtk.utils...` with `from fracture.utils...` (13 import lines).
3. Fix the relative import in `cassiopeia_petracer.py:2192` and the 6
   `"ogtk.ltr.fracture"` strings.
4. Check: `grep -rn ogtk src/` returns only text in comments or docs.

### Step 2b: Copy the needed rogtk Rust code (frozen)
Fracture uses: `assemble_sequences`, `optimize_assembly`, `sweep_assembly_params`
(Python wrappers in `rogtk/__init__.py` around polars plugin expressions),
`bams_to_parquet`, `bams_to_arrow_ipc`, `bams_to_arrow_ipc_htslib_optimized`,
`merge_paired_fastqs`, and the `.dna` / `.kmer` polars namespaces.

1. Find the rogtk commit that the working fracture envs use (`pip show rogtk` and
   `pip show -f rogtk` on wexac). Copy from that commit, not from rogtk master.
2. Copy these Rust files (dependency closure):
   - `fracture.rs`, `fracture_opt.rs`, `djfind.rs`, `graph_viz.rs` (assembly)
   - `expressions.rs`, `umi_score.rs` (polars plugin expressions; `expressions.rs`
     imports `umi_score`)
   - `bam.rs` (BAM to parquet/arrow), plus `parse_compression` and
     `merge_paired_fastqs` from `lib.rs`
   - New small `lib.rs` that registers only these functions.
3. Do not copy: `single_fastq.rs`, `bam_htslib*.rs`, `parallel_toy*.rs`, `main.rs`,
   `lscripts/`, benchmark docs.
4. Drop the `htslib` feature. Fracture already checks
   `hasattr(rogtk, 'bams_to_arrow_ipc_htslib_optimized')` and falls back to
   `bams_to_arrow_ipc`. This removes the C library build dependency.
5. Copy the needed Python wrappers from `rogtk/__init__.py` and `rogtk/utils.py`
   into `src/fracture/rs.py`. Replace `import rogtk` with `from fracture import rs`
   (about 10 call sites).
6. **Rename the polars namespaces** (`.dna` to `.fr_dna`, `.kmer` to `.fr_kmer`,
   17 call sites). Reason: if fracture and your rogtk are installed in the same
   env, both register `.dna`; the last import wins. Then fracture results can
   change silently when your rogtk changes.
7. Keep Cargo crate versions pinned as in rogtk 0.1.25 (`polars 0.43.1`,
   `pyo3 0.22.2`, `arrow =50.0.0`, `noodles 0.82`), and commit `Cargo.lock`.
8. Copy the rogtk history for these files too, if you want it: a second
   `git filter-repo` on a rogtk clone with `--path src/fracture.rs ...
   --path-rename src/:rust/src/`, then merge with `--allow-unrelated-histories`.

### Step 3: Packaging
1. New `pyproject.toml` (build backend `maturin`): entry points `fracture = "fracture.cli:main"`,
   `fracture-tui = "fracture.post.viewer.app:main"`; package data for the CSV,
   `config.yml` and `.tcss` files; deps and extras from decision 5.
2. `uv lock`, then `uv sync --all-extras` in a clean venv (needs a Rust toolchain).
3. Build wheels in CI (GitHub Actions + maturin) so lab users do not need Rust.

### Step 4: Check it works the same
1. Smoke test: `fracture --help`, `python -c "import fracture"`, import every
   extension module.
2. Equivalence test: run one small sample (for example `s3_3c`, subsampled) with
   the ogtk copy and with the new package, same `config.yml`. Compare the output
   parquet/arrow files with `polars.testing.assert_frame_equal`.
3. Keep that small run as the first test in `tests/` (with a tiny fixture).

### Step 5: Publish
1. `YosefLab/fracture` exists (private, empty). Push `main` to git@github.com:YosefLab/fracture.git. (You push.)
2. Install it in a clean venv on wexac and run step 4.2 there too (LSF/SLURM paths).

### Step 6 (optional, later): Remove fracture from ogtk
- One ogtk commit: delete `ogtk/ltr/fracture/`, the import in `ogtk/ltr/__init__.py`,
  and the two entry points; add a README note that points to yoseflab/fracture.
- Do this only after all WIP lives in the new repo, so new fracture work does not land in two places.

## 4. Open questions for you
1. Which wexac hosts and paths hold ogtk/rogtk clones?
2. Keep the `analyses/bayes_chimera` scripts in the new repo, or in a separate analysis repo?
3. Who in the Yosef lab owns `yoseflab/fracture` after you leave? Keep your own fork for your history.
4. Step 6: remove fracture from ogtk, or keep a copy there?
