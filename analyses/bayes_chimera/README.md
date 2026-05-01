# Chimera-Aware intBC Scoring (Phase A — Standalone)

Standalone exploration of read-level chimera detection for PEtracer libraries, folded into a weighted intBC posterior. Lives outside the production pipeline; consumes existing `parsed_reads.arrow` artefacts only.

See `~/.claude/plans/we-have-a-pressing-twinkling-quail.md` for the full plan, motivation, and exit criteria.

## Layout

- `chimera_scorer.py` — segmentation + per-position + UCHIME-style joint scoring.
- `intbc_posterior.py` — per-UMI weighted intBC posterior consuming `p_chimera`.
- `01_fit_background.ipynb` — fit per-library and combined-bulk allele backgrounds.
- `02_score_sc.ipynb` — score scc_6_6 / s3_3c, verify quality gradient.
- `03_intbc_reassignment.ipynb` — apply weighted posterior, compare to count-vote baseline.

## Inputs (host: `/archive/users/pedro/ny/`)

- Bulks: `4T1_11`, `F7_1_FACS`, `Fpp4` — each `parsed_reads.arrow`.
- SCs: `scc_6_6` (worst), `s3_3c` (better) — each `parsed_reads.arrow`.
- META reference: `ogtk/ltr/fracture/extensions/PEtracer_metas_flanks.csv`.

The bulks define the "real" allele patterns for the SC pools (the SCs are pooled from the bulks); their union is the cleanest background. The quality gradient between scc_6_6 and s3_3c is itself a sanity check.
