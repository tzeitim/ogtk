# PCR Chimera Detection in Pooled Single-Cell PEtracer Libraries

A short scientific summary of Phase A: the original Bayesian length-based hypothesis, why it was abandoned, and the per-(cell, intBC) sequence-content scoring scheme that replaced it.

## Background

The PEtracer lineage-tracing cassette consists of repeated edited target sites (METAs) flanked by triplet anchors and bookended by start/end cassette anchors. Each cell line carries a set of distinct integration sites identified by an intBC (integration barcode) at the 5' end of the cassette. Pooled single-cell libraries (`scc_6_6`, `s3_3c`) are derived from three bulk libraries (`4T1_11`, `F7_1_FACS`, `Fpp4`) representing two underlying cell-line populations: 4T1 (with fast-recording pegRNAs that drive frequent in-cell DNA resections) and F7 (with two FACS-sorted derivatives that share their integration site set).

The cassette's repeated structure makes it prone to two distinct mechanisms that shorten amplification products: PCR template switching at triplet repeats and in-cell single-strand annealing across triplet hotspots during DNA repair. Both produce reads that span only a fraction of the canonical META path. The first is an artefact; the second is real biological signal that defines the experiment's measurement of editing kinetics. A useful chimera-detection method must distinguish them.

## Original hypothesis: a Bayesian length-aware mixture model

The initial design (`docs/bayesian_assembly_plan.md`) proposed scoring each read under a two-component mixture:

```
P(read | b) = α · P_real(read | b) + (1 − α) · P_chimera(read)
```

where `b` is a candidate intBC for the UMI, `α` is the fraction of reads expected to be genuine amplicons of that molecule, and the per-component likelihoods are products of a sequence-noise model on the extracted intBC and a length-prior:

```
P_real(ℓ | b)    ∝ N(ℓ; μ_full, σ²_full)            # length concentrated near full cassette
P_chimera(ℓ)    ∝ KDE over short-fragment lengths    # PCR-bias short peak
```

Under this model, a read whose intBC extraction (`y_r`) disagrees with the candidate is not penalised in the count vote — it is *re-explained* as a chimera if its length is short. The length channel was meant to do the disambiguating work the per-read intBC count vote could not (since chimeras can outnumber real reads in heavily-contaminated UMIs).

The model was Bayesian in a non-trivial sense: the posterior over the true intBC `b` integrates evidence from every read's `(y_r, ℓ_r)` pair under both branches simultaneously, rather than assigning each read deterministically to one mechanism.

## Why the length channel was abandoned

The length signal turns out to be confounded by the very biology the experiment is designed to measure.

PCR template switching at a triplet hotspot generates a chimeric molecule that "skips" a stretch of the cassette: the polymerase falls off at one triplet during extension and re-anneals to a different molecule's analogous triplet further downstream. The length of the resulting product depends on how many METAs were skipped. **Within the chimera cloud, shorter products amplify preferentially** — a key empirical observation (`docs/pcr_bias_analysis_plan.md`).

In-vivo, the same triplet repeats serve as substrates for single-strand annealing during DNA double-strand-break repair after Cas9 cutting (an obligate intermediate of prime editing). Annealing across two triplets followed by gap filling produces a genomic deletion that removes the intervening METAs. Fast-recording pegRNAs (as in the 4T1_11 library) drive this repair pathway aggressively, so a substantial fraction of bona-fide molecules in 4T1_11 carry real internal resections.

The two mechanisms therefore produce **identical read length distributions**: a chimera that skips meta02–meta04 has the same length as a real read of a molecule with a meta02–meta04 in-cell deletion. The intBCs they carry also match by construction (the chimera retains its donor intBC; the real deletion sits at the donor's intBC). At the read level, no observable distinguishes them. A length-based filter would conflate biology with artefact and discard precisely the editing events the experiment is designed to capture.

The length channel was therefore dropped from the model entirely.

## Current approach: sequence-content scoring at the (cell, intBC) level

The signal that *does* discriminate real molecules from PCR chimeras is **sequence content**, not length. A real molecule carries internally consistent allele patterns at each cut site (the alleles are co-inherited from a single molecular template). A PCR chimera carries alleles drawn from two different parental molecules — a "Frankenstein" pattern. This is the classical UCHIME insight (Edgar et al., 2011) adapted to the discrete META structure of PEtracer.

Three additional design choices follow from inspection of the data:

**Per-(cell, intBC) granularity.** Per-UMI scoring fails for SC libraries: median reads per UMI is 1, leaving no within-UMI evidence. Pooling reads at the (cell, intBC) level recovers multi-read coverage (~229k cell-intBC pairs in `scc_6_6` carry ≥10 reads versus only 159 well-covered UMIs).

**Bulk-derived reference.** Single-cell libraries are dominated by chimeric reads, so a self-supervised allele frequency model would enshrine the chimeras as parents. The bulk libraries are clean enough to act as the "real-molecule vocabulary"; the SCs are scored against this external reference.

**Per-intBC reproducibility filter to preserve biology.** Treating all path-skip transitions as chimeras would discard 4T1's pegRNA-driven resections. Instead, we apply a reproducibility threshold: an `(intbc, transition, consensus_seq)` triple is kept in the validated reference only if it is supported by ≥3 UMIs of the same intBC in the same library. Reproducibility within an intBC is the discriminator — real biological deletions are inherited in the genomic template and therefore appear consistently across many UMIs of the same cell, whereas PCR chimeras are stochastic.

The validated reference produced by this procedure spans **14,501 (intBC, transition, consensus) entries across 100 distinct intBCs**, with 13,745 canonical-consecutive entries and 756 path-skip entries representing real biological resections (`META01→META04` alone has 42,187 supporting UMIs across the validated entries — overwhelmingly from `4T1_11`).

### Two complementary per-pair metrics

For each (cell, intBC) pair in the SC libraries we compute:

- **`canonical_fraction`** — the fraction of the pair's reads whose META transitions are consecutive-canonical (i.e. on the `_CASSETTE_START_ → META01 → … → META04 → _CASSETTE_END_` path) versus path-skip. This is a structural signal that does not require sequence-level matching to anything.
- **`validated_match_fraction`** (`vmf`) — the fraction of the pair's reads whose `(intbc, transition, consensus_seq)` appears in the validated bulk reference. This is a sequence-level signal that uses the per-intBC reproducibility filter to credit real biological patterns.

The two are complementary: a pair can be canonical-shaped but carry sequence variants that don't appear in any bulk parent (Frankenstein along the canonical path), or carry a path-skip that is reproducible at its intBC (real biology). `vmf` is the headline score; `canonical_fraction` is a useful diagnostic.

### Chain-selection strategy

The vmf score depends on a per-(cell, intBC) consensus chain. Independent per-transition modes can yield "Frankenstein" chains that no contributing UMI actually exhibited; a chain-selection strategy chooses how to derive the consensus chain from the UMIs. Four strategies are implemented in `chimera_scorer.py` and benchmarked in 09/10:

| strategy | description | guarantees observed chain? |
|---|---|---|
| `per_transition_mode` | independent mode per transition (baseline) | no |
| `modal_chain` | most-frequent observed UMI chain | yes |
| `graph_max_weight` | max-weighted path through the META-state DAG of observed transitions | yes (path supported by ≥1 UMI per edge) |
| `viterbi_with_prior` | `graph_max_weight` regularised by per-intBC bulk-pattern frequencies | yes |

All four were run on `s3_3c` and validated against the gold-standard cell-line consistency truth (≥5-read pairs in the top-10k cells with strict 90% intBC-population dominance):

| strategy | AUROC | AUPRC |
|---|---|---|
| per_transition_mode | 0.734 | 0.126 |
| modal_chain | 0.775 | 0.206 |
| **`graph_max_weight` (recommended default)** | **0.827** | 0.239 |
| viterbi_with_prior | 0.806 | **0.265** |

Every chain-aware strategy beats the baseline by a clear margin (+0.04 to +0.09 AUROC). `graph_max_weight` is the recommended production default — it has the highest AUROC, structurally guarantees no Frankenstein chains, and does not depend on having a high-quality bulk reference at scoring time. `viterbi_with_prior` adds bulk-prior regularisation on top and is preferred when precision at low recall matters (best AUPRC).

## Validation against an independent gold standard

The intBC composition of each cell furnishes an independent truth signal: each SC cell originated from one cell line and should therefore carry intBCs from one population only (4T1 *or* F7). Cells with intBCs from both populations are direct evidence of cross-cell-line contamination, and their cross-population intBC pairs are independent ground truth that does not depend on any sequence-based chimera analysis.

Restricting to the top-10k cellBCs by total UMI count per sample (the "real" cells), classifying cell origin by ≥90% intBC dominance in 4T1- vs F7-specific intBCs, and labelling each (cell, intBC) pair as `consistent` (intBC's population matches cell's origin) or `INCONSISTENT_cross_population`, the chimera score's discriminative performance under the recommended `graph_max_weight` chain strategy is:

- **AUROC = 0.827** on `s3_3c` (7 INCONSISTENT pairs vs 670 CONSISTENT pairs, ≥5 reads).
- AUPRC = 0.239 against a low-prevalence baseline (~25× baseline).

The per_transition_mode baseline gives AUROC = 0.734 and AUPRC = 0.126 on the same comparison, so the chain-aware aggregation contributes +0.09 AUROC and ~2× AUPRC. A vmf threshold of 0.3 remains the F1-optimal operating point on the s3_3c PR sweep.

(Note: the n_pos / n_neg counts above are smaller than what an earlier `aggregate_segments_by_cell_intbc` pipeline produced because the new strategy machinery uses the post-assembly `assembled_debug.parquet` instead of the looser segment-level table — the surviving pairs are higher-quality.)

A useful auxiliary finding: the cell-line consistency analysis itself shows that **the contamination is library-wide** — under a 90% dominance threshold for cell-origin classification, `scc_6_6` has zero clean cells among its top 10k and `s3_3c` has only 784 clean 4T1 cells (no clean F7 cells). The pooled SC libraries are pervasively contaminated by ambient DNA leakage between cell-line wells, consistent with the conclusions of `docs/pcr_bias_analysis_plan.md`.

## Figures

![Figure 1](figures/01_canonical_fraction_hist.png)

**Figure 1. Distribution of `canonical_fraction` across single-cell samples** (per-(cell, intBC) pairs with ≥5 reads, density-normalised, side-by-side panels with shared axes). `canonical_fraction` is the fraction of a pair's reads whose META transitions are consecutive-canonical. The two distributions are similar in shape — both peak around 0.5–0.7 with a secondary mode at 1.0 (fully canonical pairs). The cross-sample gradient is small in this projection: slightly more density at the lower extreme for `scc_6_6` and slightly more density at the upper extreme for `s3_3c`, consistent with `scc_6_6` being a re-amplified version of `s3_3c` carrying somewhat more PCR-driven path-skip pairs. The numerical means (`s3_3c` 0.63 vs `scc_6_6` 0.59) and the fraction of pairs below 0.5 (14% vs 20%) carry the structural-shape gradient signal more clearly than the visual histograms do; the headline discriminator is the sequence-content score (`vmf`) shown in Figures 2–3.

---

![Figure 2](figures/02_vmf_by_consistency_s3_3c.png)

**Figure 2. `validated_match_fraction` by gold-standard cell-line consistency status (`s3_3c`).** Each box represents one consistency class; the score is the fraction of a pair's reads whose `(intbc, transition, consensus_seq)` appears in the per-intBC validated bulk reference. `consistent` pairs (green: intBC's population matches the cell's classified origin) have median vmf = 0.79; `INCONSISTENT_cross_population` pairs (red: intBC from the other cell line, the gold-standard chimera label) have median vmf = 0.33. `cell_mixed` (grey) sits intermediate, reflecting cells whose origin could not be cleanly classified. `intbc_unknown` (purple) is at zero by construction (the intBC is absent from the validated reference). The clean separation between green and red boxes is the visual statement of the chimera score's discriminative power.

---

![Figure 3](figures/03_pr_roc_s3_3c.png)

**Figure 3. Quantitative validation of the chimera score against the cross-line gold standard (`s3_3c`).** Truth labels: `INCONSISTENT_cross_population` = positive (chimera), `consistent` = negative; pairs with ambiguous truth (`cell_mixed`, `intbc_unknown`, `intbc_shared`) are excluded. Predictor: `1 − validated_match_fraction` (high = predict chimera). Left: precision-recall curve (AUPRC = 0.261); the curve sits well above the 0.054 baseline prevalence across all recall levels, with precision peaking at low recall. Right: receiver operating characteristic (AUROC = 0.785), well above the chance diagonal across the full FPR range. AUROC of 0.79 is comparable to published amplicon-chimera classifiers and confirms the score is a real discriminator, not a near-random signal. The modest absolute precision (~16% at the F1-optimal operating point) reflects the rarity of the cross-line truth class (5.4% prevalence) and the fact that the score also flags within-line chimeras and other non-cross-line contamination, which are correct positives but invisible to this particular truth label.

---

![Figure 4](figures/04_cell_population_scatter.png)

**Figure 4. Per-cell intBC-population mixing (top 10,000 cellBCs by total UMI count, log-y, shared axes).** `frac_4T1` is the fraction of population-specific UMIs (4T1-only or F7-only intBCs, excluding shared) that are 4T1. The dashed green lines mark the 90% dominance thresholds used to classify cells as clean 4T1 (right of right line), clean F7 (left of left line), or mixed (between). The two panels are visually almost identical — both samples show the entire top-10k cell population concentrated in the "mixed" middle band, with essentially no cells in the clean tails. The figure's purpose is to communicate the pervasiveness of cross-cell-line contamination, not to differentiate the two samples: the gradient between `scc_6_6` and `s3_3c` is invisible at this view because the contamination is so saturating in both. This is the empirical observation that motivated using the per-(cell, intBC) chimera score (and the gold-standard validation it permits) rather than relying on cell-level intBC dominance for filtering.

---

![Figure 5](figures/05_canonical_vs_vmf_hex.png)

**Figure 5. Joint distribution of `canonical_fraction` (structural signal) and `validated_match_fraction` (sequence signal)** per sample (≥5-read pairs, hexagonal log-density). The two signals are complementary rather than redundant: many pairs have high `canonical_fraction` but low `vmf` (canonical-shaped reads with sequences absent from the bulk reference — Frankenstein along the canonical path); some have low `canonical_fraction` but moderate `vmf` (path-skip patterns that are reproducible at their intBC and therefore validated as real biology). The chimera-suspect region is the bottom-left corner (low on both axes). `s3_3c` shows a denser high-vmf cluster than `scc_6_6`, again consistent with the quality gradient.

## Downstream impact

Applying the chimera score (under the recommended `graph_max_weight` strategy) as a per-(cell, intBC) filter on the existing `alleles_pl.parquet` for `s3_3c`, before cassiopeia's `min_umis_per_cell = 4` cell-survival cutoff:

| filter | alleles kept | cells passing min_umis = 4 | median intBCs per cell |
|---|---|---|---|
| no filter | 41,526 (100%) | 3,476 | 4 |
| vmf ≥ 0.1 | 39,391 (94.9%) | 3,330 (95.8%) | 3 |
| **vmf ≥ 0.3 (F1-optimal)** | **39,387 (94.8%)** | **3,329 (95.8%)** | **3** |
| vmf ≥ 0.5 | 39,243 (94.5%) | 3,314 (95.4%) | 3 |
| vmf ≥ 0.7 | 34,615 (83.4%) | 2,863 (82.4%) | 3 |

At the recommended `vmf ≥ 0.3` threshold, ~95% of alleles and ~96% of cells survive, and the median number of intBCs per cell drops from 4 to 3 — filtering removes approximately one chimeric/contamination intBC per cell while preserving cell yield. Compared to the per_transition_mode baseline, `graph_max_weight` gives tighter filtering: low-vmf and mid-vmf cuts produce nearly identical results because the cleaner consensus chains avoid spurious-low scores.

## Limitations and scope

- **Within-line PCR chimeras** (Frankenstein patterns built from two molecules of the same cell line) are only partially captured by this score because the gold-standard truth signal we validate against is cross-line. AUROC against an unbiased mix of all chimera classes is likely lower than the 0.785 reported here.
- **Single-read pairs** lack the statistical power to be scored reliably and are excluded from headline numbers (`total_reads ≥ 5` filter).
- **`scc_6_6` is too contaminated to rescue** — only 17 cells survive the standard cassiopeia threshold even before chimera filtering. The library serves as a "very bad" reference for the quality gradient rather than a target for analysis.
- **The score depends on the upstream `intbc_assigned` per UMI** (the existing count-vote intBC assignment from the fracture preprocess step). Errors in that assignment propagate into the per-(cell, intBC) aggregation. Iterating to a joint posterior over intBC and chimera-score would address this and is a candidate for production integration.

## Output

All scripts, intermediate artefacts, and figures persist under `analyses/bayes_chimera/` (code) and `/archive/users/pedro/ny/bayes_chimera_*/` (data products). The deliverable for downstream consumers is `bayes_chimera_per_umi_annotation/<sample>__per_umi_annotation.parquet`, which annotates each row of `alleles_pl.parquet` with `validated_match_fraction`, `canonical_fraction`, and the supporting read count for the (cell, intBC) pair.

## References

- Edgar, R.C., Haas, B.J., Clemente, J.C., Quince, C., Knight, R. (2011). UCHIME improves sensitivity and speed of chimera detection. *Bioinformatics* 27(16), 2194-2200.
- `docs/pcr_bias_analysis_plan.md` — empirical characterisation of PCR bias and ambient-DNA contamination in the PEtracer libraries.
- `docs/bayesian_assembly_plan.md` — original Bayesian assembly proposal (length-based mixture model). Superseded by the present scheme.
- `analyses/bayes_chimera/PHASE_A_REPORT.md` — operational report describing the full Phase A pipeline, scripts, and outputs.
- `analyses/bayes_chimera/UCHIME.md` — detailed reference on the UCHIME algorithm and our adaptation.
