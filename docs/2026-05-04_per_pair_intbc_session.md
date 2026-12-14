# Per-(cell, intBC) pipeline experiments — 2026-05-04 session

## Where we stand

The s3_3c single-cell tree builder produces a near-empty character matrix because
each cell typically carries only **1 detectable intBC** in the tree, even though
the cassette is designed for ~17 integrations. This session tested four per-pair
selection strategies and one whitelist-expansion change to figure out which
levers actually move the per-cell intBC count.

**Headline results** (s3_3c, `min_molecule_len: 500`, `spanning_deletions: unedited`,
`tree_subsample.cellBC.top_x: 5000`, `tree_subsample.intBC.top_x` varies):

| version                                    | pairs   | cells  | intBCs in tree | char-mat | ≥2 intBC | ≥3 intBC |
|--------------------------------------------|---------|--------|----------------|----------|----------|----------|
| baseline (per-UMI, original whitelist=17)  |  7,322  |  5,821 | 17             | 5000×255 |   21.1%  |   4.1%   |
| v1 (longest valid raw read per pair)       |  8,155  |  6,713 | 17             | 5000×255 |   17.7%  |   3.3%   |
| v2 (longest per-UMI contig per pair)       |  7,088  |  5,673 | 17             | 5000×255 |   20.6%  |   3.8%   |
| v3 (per-position consensus per pair)       |  7,602  |  5,935 | 17             | 5000×255 |   22.7%  |   4.7%   |
| **v3 + bayes-90 whitelist + top_x=40**     | 12,733  |  8,487 | 70 (alleles_pl)<br>40 (tree) | **5000×600** |   35.9%  |   10.4%  |

The **whitelist expansion (17→90 intBCs) + top_x=40 in tree subsample** is the
single largest change: pairs +67%, cells +43%, share of cells with ≥3 intBCs
**doubled** (4.1% → 10.4%). All gains are in the underlying data; per-pair
selection strategy (v1/v2/v3) only moves things by single-digit percent at fixed
filters.

## What we learned

1. **`min_molecule_len: 500` is the right filter.** Lowering it (we tried 200)
   admits PCR-chimera-shortened molecules — specifically a stereotyped 426 bp
   template-switch product that accounts for 78% of rejected reads. Don't
   change it without a stronger replacement filter.

2. **Per-pair representative selection at fixed filters doesn't move much.**
   v1 (longest valid raw read with anchors+length+intBC checks) modestly beats
   baseline (+11% pairs); v2 (longest per-UMI contig, no checks) admits chimera
   shortcuts and roughly ties baseline; v3 (per-position consensus across UMIs)
   gives the best per-cell quality (≥3 intBC: 4.7% vs baseline's 4.1%) but the
   gain is small.

3. **De Bruijn assembly across UMI contigs (rogtk shortest_path) is buggy for
   our data.** It cuts chimeric shortcuts through shared cassette flanks,
   returning ~232 bp contigs for inputs that are 600+ bp identical pairs.
   Switched v3 to per-position consensus (numpy majority vote at each base
   position across UMIs of the same pair). That works.

4. **The dominant bottleneck is the intBC universe, not the per-pair logic.**
   The pre-existing `pe_whitelist.parquet` has only 17 unique intBCs but bayes
   refine produces 90. The 73 dropped intBCs include several with thousands of
   cells of support — they were being silently filtered out by the whitelist
   gate, not because they're noise but because the whitelist file was narrower
   than what bayes had independently validated against the bulk reference.

5. **`tree_subsample.intBC.top_x` is the second cap.** It clamps the tree
   builder's character matrix to N intBCs even after a wider whitelist admits
   more. With 17 → 40, character matrix grows from 255 → 600 cols and the
   per-cell intBC count distribution improves accordingly.

6. **The 1-intBC-per-cell ceiling is mostly biology + depth, not a bug.**
   For high-UMI cells (≥100 UMIs), the funnel is:
   ```
   raw observed:                    median 82 distinct intBCs / cell
   per-UMI dominant (intbc_filter): median 48
   bayes-refined + vmf ≥ 0.3:       median  4
   ```
   Most of the raw 82 are PCR chimera artifacts — bayes correctly reduces to
   ~4. Then the strict `min_molecule_len=500` filter (correctly rejecting short
   molecules as chimeras) reduces 4 → 1 because minority intBCs typically have
   1-2 UMIs and at least one of those needs to align to a 500+ bp `Seq`.

## Open work

### Critical next step — intBC error correction (pending)

ONT errors create near-miss intBCs (e.g., real intBC X with 5 UMIs splits into
"X with 4 UMIs" + "X' with 1 UMI" where X' is X with a 1-bp ONT error). This
dilutes per-(cell, intBC) coverage and pushes minority intBCs below the
min_molecule_len threshold.

**Approach**: collapse near-miss intBCs to nearest bulk-reference intBC by
Hamming distance ≤ 2.

- Universe: ~57k unique `intbc_assigned` values from parsed_reads
- Truth set: 100 intBCs in `per_intbc_entries.parquet` (bulk reference)
- For each observed: compute Hamming distance to each bulk; if min ≤ 2, map
- Re-run bayes_chimera with corrected per-UMI intBCs → expected to recover
  more (cell, intBC) pairs and lift per-cell intBC count
- Tooling already exists:
  - `ogtk.UM.string_hamming_distance` + `ogtk.UM.merge_all` (Python, multiprocessing)
  - **`rogtk.HammingExpr.distance(target: str)` and `.within(target: str, max_distance: int = 1)`** — Rust polars expressions, registered as `pl.col(seq).hamming.distance(literal_target)` (target must be a literal, not an expression). Verified callable.
- Approach: register a polars expression that computes per-row min-distance over
  the bulk-100; assign to closest within threshold. Should run in seconds for
  ~57k unique observed × 100 truth sequences.

### Other things to try

- **Sweep vmf threshold** (currently 0.3) — once intBC error correction is in,
  re-tune. May admit more legitimate (cell, intBC) pairs.
- **Refine fallback for unassignable UMIs** — the funnel earlier showed 14% of
  UMIs become "unassignable" because their per-segment consensus doesn't exact-
  match any bulk entry. With error-corrected intBCs this should shrink, but a
  count-vote fallback for the remainder is still worthwhile (recovers cells
  whose UMIs are entirely chimeric-suspect at the per-segment level).
- **Sweep `tree_subsample.intBC.top_x`** between 25 and 60 once the data
  stabilises. Currently 40 is a chosen middle ground; the sweet spot depends on
  matrix-density vs information trade-off.

## Key files and locations

### Workdir: `/home/gruengroup/pedro/projects/lt/workdir/20260202_pe/s3_3c/`

| Directory                       | Contents                                                  |
|---------------------------------|-----------------------------------------------------------|
| `backup_per_umi/`               | Original per-UMI baseline (untouched)                    |
| `v1_results/`                   | v1 (longest valid raw read), min=500                      |
| `v2_results/`                   | v2 (longest per-UMI contig), min=500                      |
| `v3_results/`                   | v3 (per-position consensus), min=500                      |
| `v3_w90_results/`               | v3 + bayes-90 whitelist, top_x=17                          |
| **`v3_w90_top40_results/`**     | **v3 + bayes-90 whitelist + top_x=40 — best so far**      |
| `v1_results_lowered_filter/`    | Earlier v1 run with min=200 (kept for reference; do not trust) |
| `v2_results_lowered_filter/`    | Earlier v2 run with min=200 (same caveat)                |

Each `*_results/` has: `alleles_pl.parquet`, `alleles_pl_collapsed_*.parquet`,
`trees/test/span_unedited/{character_matrix.parquet, newick.txt, tdata.h5td, *.png}`,
`figures/`, `pipeline.log`.

### Per-pair contig files (in workdir root)

- `contigs_segmented_filtered_valid_per_pair.arrow` — v1 input (longest valid raw read per pair, 31,740 rows)
- `contigs_segmented_filtered_valid_v2.arrow` — v2 input (longest per-UMI contig per pair, 78,246 rows)
- `contigs_segmented_filtered_valid_v3.arrow` — v3 input (per-position consensus per pair, 78,246 rows)
- `contigs_segmented_filtered_valid.arrow` — the file the pipeline reads (currently the v3 file; backup is in `backup_per_umi/`)

### Config files (in `/home/gruengroup/pedro/projects/lt/conf/`)

- `20260131_10x_ont.yml` — original config, untouched
- `20260131_10x_ont_per_pair.yml` — modified config used for v1/v2/v3 runs:
  - `steps: []` (skip preprocess/fracture/chimera_filter — using pre-built per-pair contigs)
  - `extension_steps.cassiopeia_petracer: [build_trees]` only (skip alignment after first run)
  - `intbc_whitelist_path: pe_whitelist_bayes90.parquet` (expanded from original `pe_whitelist.parquet`)
  - `tree_subsample.intBC.top_x: 40` (raised from 17)
  - `tree_subsample.cellBC.top_x: 5000`
  - `min_molecule_len: 500`
  - `spanning_deletions: unedited`
  - `collapse_method: mode_umi`
- `pe_whitelist.parquet` — original 17-intBC whitelist
- `pe_whitelist_bayes90.parquet` — new file built from bayes-validated intBC set (90 entries)

### Bulk reference

- `/archive/users/pedro/ny/bayes_chimera_bg/validated_per_intbc/per_intbc_entries.parquet` — 14,501 entries, 100 unique intBCs, schema `(intbc, start_meta, end_meta, consensus_seq, n_umis_max, n_umis_total, validating_libraries)`.

### Standalone scripts (in `/tmp/`, will be cleaned up)

- `select_pair_representatives.py` — generates v1 contigs (longest valid raw read per pair)
- `v2_longest_per_umi_contig.py` — generates v2 contigs
- `v3_consensus_per_pair.py` — generates v3 contigs (per-position consensus)
- `build_bayes_whitelist.py` — generates `pe_whitelist_bayes90.parquet`
- `final_compare.py` — comparison report across versions

These should be moved into the repo (`analyses/bayes_chimera/` is the right home) before the /tmp directory is wiped.

## How to resume

To continue from this state:

1. Ensure `contigs_segmented_filtered_valid.arrow` in the workdir is the desired
   per-pair contigs file (v1/v2/v3, depending on what you want to test). Backup
   of the original per-UMI version is in `backup_per_umi/`.

2. The modified YAML at `conf/20260131_10x_ont_per_pair.yml` is wired to run
   only the cassiopeia extension's `build_trees` step. If you also want to
   regenerate `alleles_pl` (e.g., after changing whitelist or `intbc_filter`
   parameters), restore the full extension list:
   ```yaml
   extension_steps:
     cassiopeia_petracer:
       - classify_cassettes
       - regenerate_filtered_qc
       - plug_cassiopeia
       - build_trees
   ```

3. Run with:
   ```bash
   srun --mem=64G --cpus-per-task=8 bash -lc '
     eval "$(/home/gruengroup/pedro/miniforge3/bin/conda shell.bash hook)"
     source ~/miniforge3/etc/profile.d/mamba.sh
     mamba activate cas11
     cd ~/projects/lt
     python ~/src/ogtk/ogtk/ltr/fracture/cli.py \
       --config conf/20260131_10x_ont_per_pair.yml \
       --target-sample s3_3c
   '
   ```
   (drop `--pty`; the slurm controller was down at end-of-session, so a direct
   `bash -lc '...'` without `srun` also works on the local machine.)

4. **Next implementation work**: write the intBC error-correction step. Start
   by registering a polars expression that, for a column of observed intBCs,
   computes `min(hamming(observed, t) for t in bulk_100)` and assigns the
   nearest bulk intBC if min ≤ 2. Use `rogtk.HammingExpr` for the per-pair
   distance — fast Rust path. Apply at the `intbc_assigned` stage in
   `parsed_reads`, then re-run from `chimera_filter` onward.
