# Outlook — items to revisit

A scratch doc for things noticed in passing that aren't blocking but deserve a follow-up.

## META19 → _CASSETTE_END_ phantom transitions in the 5mer libraries

**Observation.** In the 5mer bulk libraries (4T1_11, F7_1_FACS, Fpp4) the assembled segments include a small set of transitions involving META05–META19 that don't belong to the 5mer cassette. Among these, the **`META19 → _CASSETTE_END_` transition is unexpectedly enriched (~1,580 UMIs in F7_1_FACS)** compared to other META05+ transitions (most under a few hundred UMIs).

**Likely mechanism (untested).** `segment_by_metas` performs fuzzy matching (1–2 mismatches) against every META in `PEtracer_metas_flanks.csv`, which is a union across cassette types (5mer, 10mer, 20mer all share META names). META05–META19 sequences occasionally fuzzy-match random ~20 bp windows in long reads, producing phantom segments at non-canonical transitions.

**Why META19 specifically is enriched** is unclear. Hypotheses:

- META19's 20 bp sequence has high similarity to something in the cassette-end anchor region (`CTGCTCACCTAT`) or its surroundings, causing systematic phantom matches near the read's end.
- Some other end-of-cassette feature is being mistaken for META19.

**To check when time allows.**

1. Pull a handful of reads producing `META19 → _CASSETTE_END_` and look at where the META19-matching window sits in the read, what the surrounding context is, and how many mismatches the fuzzy match invoked.
2. Compute the edit distance between META19's reference sequence and the cassette-end region of the 5mer reference (`pe_5mer_ref.fa`). If they're within 1–2 of each other, the systematic phantom is explained.
3. If confirmed, options:
   - Restrict the metas table passed to `segment_by_metas` to the cassette-type-specific subset (only METAs 1–4 for 5mer).
   - Tighten the fuzzy-match wildcard for non-canonical METAs.

**Impact on current analysis.** Negligible — these phantom transitions are ~0.5% of all segment rows and are filtered out by restricting analysis to canonical transitions. Documenting in case the same metas table is reused in a new cassette type and the phantom rate is much higher there.
