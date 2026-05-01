# UCHIME — chimera detection for amplicon-style reads

## Origin

Edgar et al. 2011, originally for 16S rRNA where PCR template-switching produces hybrid reads from two source organisms. Now standard in QIIME, VSEARCH (`--uchime3_denovo`), DADA2 (`removeBimeraDenovo`).

## The single idea

A real read should look like *one* abundant sequence in your dataset. A chimera is a Frankenstein: it doesn't match any single sequence well, but it *does* match a *concatenation* of two abundant sequences.

> A read is chimera-suspect if you can split it into two halves and find two known parents — one matching the prefix, one matching the suffix — that together explain the read better than any single parent.

That's the whole insight. Everything else is mechanics.

## The algorithm

For a query read `q` and a parent set (the abundant patterns in the dataset):

1. **Single-parent baseline.** Find the parent matching `q` end-to-end. Score = `S_single`.
2. **Parent-pair search at every break-point.** For each candidate split `b` along `q`:
   - Best parent matching `q[:b]` (prefix).
   - Best parent matching `q[b:]` (suffix).
   - Combined score = `S_chimera(b)`.
3. **Score ratio.** `R = max_b S_chimera(b) / S_single`. Large `R` → query splits more cleanly into two popular halves than any single parent explains it → flag chimera.
4. **Quality controls** (classical UCHIME):
   - Two parents must be distinct.
   - Each parent should be more abundant than the query (prevents real-but-rare reads being declared chimeras of themselves).
   - Optional: scan multiple break-points and pick the cleanest.

## How we adapt it to PEtracer

The cassette has discrete META boundaries, so break-points are NOT arbitrary positions along a continuous sequence — they are the META transitions themselves. There are only `M − 1` candidate splits, not thousands. Dramatically simpler and cheaper than canonical UCHIME on raw sequence.

**The unit is the UMI, not the read.** A UMI's "consensus pattern" is the modal `segment_seq` per (umi, transition) computed from `intermediate/segments_debug.parquet` — one row per (sbc, umi, transition). UCHIME then asks whether this consensus is better explained by a single bulk parent or a Frankenstein of two. This matches the decision unit of the intBC vote (per-UMI), keeps memory bounded (~1M UMIs vs ~5M reads in scc_6_6), and lets us layer a complementary signal: **within-UMI heterogeneity** (reads of the same UMI disagreeing at any transition is direct chimera evidence even without population context).

What we keep from canonical UCHIME:

- Parent set = top-K joint-pattern table over the bulk libraries.
- A UMI is "explained" by a parent iff its consensus allele at every transition matches that parent's allele exactly.
- `S_chimera(b)` = (frequency of best prefix-matching parent) × (frequency of best suffix-matching parent).
- `R = max_b S_chimera(b) / S_single`.

What we adapt:

- Discrete allele match per META transition, not fuzzy nucleotide alignment.
- Parent abundance comes from bulk-derived joint frequencies, not the sample itself — exploiting the fact that the SC libraries are pooled FROM the bulk pool. Cross-library mode is more robust than self-supervised because chimera-dominated SCs would otherwise enshrine chimeras as parents.
- Combined with within-UMI heterogeneity (signal A): final per-UMI `p_chimera = max(p_chimera_a, p_chimera_b)`, with a hard floor that forces `p_chimera = 1.0` when within-UMI agreement falls below a threshold (severe disagreement = certain chimera evidence).

## What it doesn't do

Two failure modes carry over to our setup:

1. **Real-but-rare reads look chimeric.** A genuinely rare read of an unusual molecule has low `S_single`, and even modest `S_chimera(b)` makes its ratio look bad. Classical UCHIME's "parents must be more abundant than the query" check partially fixes this; we layer a similar safeguard via Stage 1 routing (bottom tail of `S_indep` bypasses Stage 2).
2. **Identical chimera vs real-deletion patterns.** PCR template-switching at a triplet hotspot and in-vivo single-strand-annealing deletion at the same triplet produce identical allele patterns. UCHIME would call one of them a chimera because the pattern can be split — but it's actually two real reads of the deletion. UCHIME has no signal to disambiguate; this is a residual limitation we accept.

## How we turn `R` into `P(chimera)`

UCHIME's raw output is a positive ratio `R` (large = chimera-suspect). The weighted intBC posterior wants a probability. We do:

1. Take `log R`.
2. Look at the distribution of `log R` across all Stage-2 reads — should be bimodal if the scorer has signal (clear chimeras vs clear real reads).
3. Find the valley between the two modes.
4. Calibrate a sigmoid centred at that valley: `P(chimera) = sigmoid(slope · (log R − midpoint))`.

Data-driven, no hard threshold. If the distribution is *not* bimodal (the monomorphic-donor failure), the sigmoid produces ~0.5 for everything — the honest result: "I can't tell".

## Where this fits in the larger plan

- **Stage 1 (per-position pre-filter):** reads in the top tail of `S_indep` (very common patterns) and the bottom tail (very rare patterns) bypass Stage 2 with `P(chimera) = 0`. Cheap; routes only the borderline middle band into UCHIME.
- **Stage 2 (UCHIME):** as above.
- **Combined `P(chimera)`** is consumed by the per-UMI weighted intBC posterior as `w_r = 1 − P(chimera)` per read.

See `chimera_scorer.py` for the implementation and the plan file for the larger context.

## References

- Edgar, R.C., Haas, B.J., Clemente, J.C., Quince, C., Knight, R. (2011). UCHIME improves sensitivity and speed of chimera detection. *Bioinformatics* 27(16), 2194-2200.
- Edgar, R.C. (2016). UCHIME2: improved chimera prediction for amplicon sequencing. *bioRxiv* 074252.
