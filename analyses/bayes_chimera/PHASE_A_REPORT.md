# Bayesian Chimera Detection — Phase A Report

## Context

PEtracer single-cell libraries are heavily contaminated by PCR chimeras and ambient DNA (`docs/pcr_bias_analysis_plan.md`). The original goal was a Bayesian intBC-UMI scorer (`docs/bayesian_assembly_plan.md`); Phase A explored whether a simpler chimera-detection strategy applied to the existing pipeline outputs could deliver a useful per-(cell, intBC) chimera score without restructuring the production code.

This report documents what we built, what we learned, and how to consume the output.

## What we built

All scripts under `analyses/bayes_chimera/`, run from the ogtk repo root via the cas11 conda env. Outputs persist to `/archive/users/pedro/ny/bayes_chimera_*/`.

| Script | Purpose | Output |
|---|---|---|
| `chimera_scorer.py` | Pure helpers (no pipeline imports for the production-relevant path): canonical-path utilities, per-position frequency fitting, joint-pattern fitting, Stage 1 (per-position lookup) + Stage 2 (UCHIME-style break-point), per-(cell, intBC) aggregation. | — |
| `intbc_posterior.py` | Per-UMI weighted intBC posterior (count vote with extraction noise + chimera-aware filter). | — |
| `01_fit_background.py` | Fit per-library + combined-bulk allele background from `assembled_debug.parquet` (per-UMI consensuses, post-assembly). Filter to canonical 5mer transitions. | `bayes_chimera_bg/{per_library/<sample>,combined}/{per_position,joint_patterns}.parquet` |
| `02_score_sc.py` | Score SCs against bulk backgrounds via Stage 1 + Stage 2. (Superseded by 09 for the per-intBC approach.) | `bayes_chimera_scores/<sample>__<bg_mode>.parquet` |
| `04_well_covered_validation.py` | Method validation on bulk UMIs with `_n_segments ≥ 3` per transition (multi-read coverage where assembly's error correction is reliable). Confirmed the approach has signal. | `bayes_chimera_validation/<sample>__well_covered_*.parquet` |
| `06_validated_bulk_reference.py` | First-pass chimera-cleaned bulk reference (filter on `p_chimera < 0.1` + `canonical_fraction == 1.0`). Superseded by 08 because it rejects bona-fide biology. | `bayes_chimera_bg/validated/` |
| `08_per_intbc_reference.py` | **The validated reference we use.** Joins `parsed_reads` (intbc_assigned per UMI) with `assembled_debug` (consensus per transition); keeps `(intbc, transition, consensus_seq)` entries supported by ≥3 UMIs of the same intBC in the same library. Includes both canonical-consecutive and reproducible skip transitions (real biological resections). | `bayes_chimera_bg/validated_per_intbc/per_intbc_entries.parquet` |
| `09_sc_against_per_intbc.py` | **The deliverable scoring script.** Per-(cell, intBC) `canonical_fraction` and `validated_match_fraction` against the per-intBC reference. | `bayes_chimera_sc_per_intbc/<sample>__sc_per_intbc_scored.parquet` |
| `10_cellline_validation.py` | Independent gold-standard validation: classify each top-10k cell as 4T1 vs F7 by intBC population dominance; check whether our chimera score correctly identifies cross-line inconsistent (cell, intBC) pairs. PR sweep + AUROC/AUPRC. | `bayes_chimera_cellline_validation/<sample>__*.parquet` |
| `11_visualize.py` | Headline plots: canonical_fraction histograms, vmf-by-consistency boxplots, PR/ROC curves, per-cell scatters, joint distributions. | `figures/01..05*.png` |
| `12_downstream_impact.py` | Joins per-(cell, intBC) score onto `alleles_pl`; reports impact on cell yield at various vmf thresholds. Emits per-UMI annotation parquet for downstream consumers. | `bayes_chimera_per_umi_annotation/<sample>__per_umi_annotation.parquet` |
| `UCHIME.md` | Reference doc on the UCHIME algorithm and our adaptation. | — |
| `outlook.md` | Open follow-ups (e.g. META19 phantom transitions). | — |

## Key results

### 1. The bulk libraries split into two cell-line populations

Validated intBC reference contains 100 distinct intBCs:

| intBC source | n intBCs |
|---|---|
| 4T1_11 only (4T1 line) | 30 |
| F7_1_FACS + Fpp4 (same parental line, two FACS sorts) | 69 |
| F7_1_FACS only | 1 |

Cells in the SC libraries originate from one of these two populations. Cells with intBCs from BOTH populations are direct cross-cell-line contamination evidence.

### 2. UCHIME on bulk libraries reveals expected PCR-chimera rates

On full-coverage bulk UMIs (`_n_segments ≥ 3` AND covers all 5 canonical transitions):

| Sample | Stage-2-scored UMIs | Mean p_chimera |
|---|---|---|
| 4T1_11 | 4,332 | 0.006 |
| F7_1_FACS | 73,185 | **0.14** |
| Fpp4 | 59,206 | **0.14** |

F7_1_FACS / Fpp4's ~14% chimera rate is biologically plausible for amplicons with triplet repeats. 4T1_11's lower number reflects its biased subset of full-coverage UMIs (most 4T1_11 UMIs are path-skip, captured separately by `canonical_fraction`).

### 3. Per-intBC reference preserves bona-fide biological resections

4T1_11 has fast-recording pegRNAs producing many real in-cell deletions through triplet hotspots. The ≥3-UMI-per-(intBC, pattern) reproducibility filter in 08 captures these as *validated* path-skip patterns:

| Path-skip transition | Validated (intBC, consensus) entries | Total UMI support |
|---|---|---|
| `META01 → META04` | 83 | **42,187** |
| `_CASSETTE_START_ → META04` | 108 | **38,525** |
| `_CASSETTE_START_ → META03` | 65 | **54,654** |
| `META01 → META03` | 81 | **36,865** |

Without the per-intBC reproducibility filter (i.e. using the 06 simple `canonical_fraction == 1.0` filter), all of these were thrown away as chimeras. The biology now correctly survives into the reference.

### 4. The per-(cell, intBC) score discriminates cross-line contamination

s3_3c, gold-standard cell-line consistency labels (top 10k cells, ≥5-read pairs):

| Consistency status | n pairs | mean validated_match_fraction |
|---|---|---|
| **CONSISTENT** (intBC's population matches cell's origin) | 2,942 | **0.69** |
| **INCONSISTENT** (intBC from wrong population) | 169 | **0.33** |
| cell_mixed (cell origin not cleanly determinable) | 64,044 | 0.46 |

Precision/recall sweep on the consistent vs inconsistent labels:

| vmf threshold | Precision | Recall | F1 |
|---|---|---|---|
| 0.05 | 0.169 | 0.290 | 0.214 |
| 0.30 | 0.155 | 0.467 | 0.233 |
| 0.50 | 0.134 | 0.674 | 0.224 |

**AUROC = 0.79** on s3_3c — solid discrimination. Practical precision is modest (~16%) because the cross-line-INCONSISTENT class is only 5% of truth-labeled pairs; the score also catches *other* chimera classes (within-line chimeras, missing-from-reference patterns), which dilutes precision against the cross-line-only truth label.

### 5. Quality gradient confirmed

Mean validated_match_fraction (≥5 reads, all (cell, intBC) pairs):
- **s3_3c**: 0.46 (the analysis-relevant SC library)
- **scc_6_6**: 0.34 (same material as s3_3c with more PCR cycles → expected to be worse)

Pairs with vmf == 0 (zero-match, strong chimera flag):
- s3_3c: 18.8%
- scc_6_6: 34.2%

### 6. Cell-level contamination is pervasive in scc_6_6

Among top 10k cells (cells we actually loaded), under a 90% intBC-dominance threshold for cell-line classification:
- scc_6_6: **0** clean cells (all 10k have intBCs from both 4T1 and F7 populations)
- s3_3c: 784 clean 4T1 cells, 0 clean F7 cells, 9,216 mixed

This is the ambient-DNA contamination story (`pcr_bias_analysis_plan.md`) made concrete: contamination is so pervasive that nearly every real cell receives some leaked UMIs from the other line.

## How to consume the output

The deliverable is `bayes_chimera_sc_per_intbc/<sample>__sc_per_intbc_scored.parquet` with columns:

| Column | Meaning |
|---|---|
| `cbc` | 10x cell barcode |
| `intbc` | intBC assigned to UMIs (the count-vote intbc_assigned from preprocess) |
| `total_reads` | reads contributing to this (cell, intBC) pair |
| `n_transitions_covered` | distinct canonical transitions the pair covers |
| `canonical_reads` / `canonical_fraction` | fraction of reads on consecutive-canonical transitions vs path-skip |
| `validated_reads` / `validated_match_fraction` | fraction of reads whose `(intBC, transition, consensus_seq)` matches the per-intBC validated reference (08) |

**Recommended use as a continuous quality signal:**
- `validated_match_fraction ≥ 0.5` → high-confidence real (cell, intBC) pair.
- `validated_match_fraction < 0.1` → strong chimera/contamination flag (~17% precision, ~30% recall against the cross-line gold standard; also catches other chimera classes).
- Middle band → ambiguous; treat as soft confidence weight.

**Recommended use as a binary filter:**
- Set vmf threshold around 0.3 for moderately permissive filtering (best F1 in the PR sweep).
- Restrict to pairs with `total_reads ≥ 5` — sub-5 pairs lack enough evidence to score reliably.

**Cell-level downstream:**
- For each cell, compute mean `validated_match_fraction` across its intBCs to derive a per-cell quality score.
- Cells with low mean vmf are heavily contaminated (top 10k cells in s3_3c had 0 cells classified as clean F7 under 90% dominance — the contamination is library-wide).

### 7. Downstream impact on cell yield

Applying the score as a filter on `alleles_pl` (s3_3c, before cassiopeia's `min_umis_per_cell = 4` cutoff):

| filter | alleles kept | cells passing | median intBCs/cell |
|---|---|---|---|
| no filter | 41,526 | 3,476 | 4 |
| vmf ≥ 0.1 | 40,117 (97%) | 3,385 | 3 |
| **vmf ≥ 0.3 (recommended)** | **39,320 (95%)** | **3,309 (95%)** | **3** |
| vmf ≥ 0.5 | 36,510 (88%) | 3,028 (87%) | 3 |
| vmf ≥ 0.7 | 25,954 (63%) | 2,191 (63%) | 2 |

**vmf ≥ 0.3 is the recommended balanced threshold** — drops 5% of alleles, keeps 95% of cells, and the surviving cells lose one intBC each on average (the chimeric/contamination intBCs are exactly what we want to remove).

scc_6_6 only has 17 surviving cells without filtering (12-14 with moderate filtering); too contaminated to rescue, as expected.

## Figures

In `figures/`:

- `01_canonical_fraction_hist.png` — overlay distribution of canonical_fraction, scc_6_6 vs s3_3c; quality gradient visible.
- `02_vmf_by_consistency_s3_3c.png` — boxplot of vmf by gold-standard cell-line consistency status; clear separation between CONSISTENT (median 0.79) and INCONSISTENT (median 0.33).
- `03_pr_roc_s3_3c.png` — Precision-Recall and ROC curves; AUROC = 0.785, AUPRC = 0.261 (5× the baseline of 0.054).
- `04_cell_population_scatter.png` — per-cell `frac_4T1` × `informative_umis` scatter for top-10k cells per sample; visualises the cross-line contamination per cell.
- `05_canonical_vs_vmf_hex.png` — joint distribution of `canonical_fraction` vs `validated_match_fraction` per sample; shows the two signals are complementary (some pairs high on one, low on the other).

## What we did NOT solve

- **Within-line chimeras**: PCR chimeras between two molecules of the same cell line are largely invisible to the cross-line consistency check; some are caught by vmf < 0.1 but specificity is limited.
- **Singleton-read pairs**: pairs with 1 read have no statistical power. We restrict reporting to ≥5 reads.
- **The intBC assignment itself**: we use `intbc_assigned` from the existing preprocess step. A wrong intbc_assigned propagates into our scoring. The downstream wiring step (Phase B / C) addresses this by using our score in the intBC vote itself.

## Inputs we depended on

All under `/archive/users/pedro/ny/<sample>/`:
- `parsed_reads.arrow` (or `.parquet`) — per-read `(read_id, cbc, umi, intbc, intbc_assigned, sbc)`.
- `intermediate/assembled_debug.parquet` — per-(sbc, umi, transition) consensus_seq + `_n_segments`.
- `intermediate/segments_debug.parquet` — per-(sbc, umi, transition, segment_seq) read counts (used by `aggregate_segments_by_cell_intbc`).
- `mod_5mer.fasta`, `PEtracer_metas_flanks.csv` — META reference (used implicitly via the canonical-path utility for the 5mer cassette).

## Phased follow-ups

- **B (done)**: visualize distributions (canonical_fraction histograms, vmf-by-consistency boxplots, per-cell scatters, PR curves) — see `figures/`.
- **C (done)**: per-UMI annotation join onto `alleles_pl` with downstream impact estimates — see `12_downstream_impact.py`.
- **Production integration (done)**: the algorithm is now the production
  module `ogtk/ltr/fracture/pipeline/bayes_chimera.py` and the pipeline
  extension `ogtk/ltr/fracture/extensions/bayes_chimera.py`. Both registered
  via `extensions/__init__.py`. Usage example in the extension docstring.

## Production usage

The chimera scorer is a registered FRACTURE extension. Build the per-intBC
validated reference once from the bulk libraries:

```python
from ogtk.ltr.fracture.pipeline import bayes_chimera as bc
import polars as pl
from pathlib import Path

NY = Path("/archive/users/pedro/ny")
refs = []
for sample in ["4T1_11", "F7_1_FACS", "Fpp4"]:
    pr = pl.scan_ipc(NY / sample / "parsed_reads.arrow") \
         if (NY / sample / "parsed_reads.arrow").exists() \
         else pl.scan_parquet(NY / sample / "parsed_reads.parquet")
    asm = pl.scan_parquet(NY / sample / "intermediate" / "assembled_debug.parquet")
    refs.append(
        bc.build_per_intbc_reference(pr, asm, "5mer", min_umis=3, source_label=sample)
    )
combined = bc.merge_per_intbc_references(refs)
combined.write_parquet(NY / "bayes_chimera_bg/validated_per_intbc/per_intbc_entries.parquet")
```

Then score SC samples via the extension YAML:

```yaml
extensions:
  - bayes_chimera
  - cassiopeia_petracer

extension_steps:
  bayes_chimera:
    - score
    - annotate_alleles

extension_config:
  bayes_chimera:
    cassette_type: 5mer
    chain_strategy: graph_max_weight   # default
    bulk_reference_path: /archive/users/pedro/ny/bayes_chimera_bg/validated_per_intbc/per_intbc_entries.parquet
    vmf_threshold: 0.3                  # null = annotate only, no filter
```

The extension writes:
- `<sample_wd>/bayes_chimera_scores.parquet` — per-(cell, intBC) scores.
- `<sample_wd>/alleles_pl_chimera_annotated.parquet` — `alleles_pl` rows
  annotated with `validated_match_fraction`, `canonical_fraction`,
  `pair_total_reads`; optionally filtered if `vmf_threshold` is set.

Downstream consumers (e.g. `cassiopeia_petracer`) can be configured to read
the annotated alleles file instead of the raw `alleles_pl.parquet`.
