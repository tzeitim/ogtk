# Phase A pipeline diagram

A Mermaid flowchart of the chimera-detection pipeline. Renders in any modern Markdown viewer (GitHub, VSCode, JupyterLab).

```mermaid
flowchart TB
    classDef bulkInput fill:#fff7e6,stroke:#a06000,color:#1f1f1f
    classDef scInput   fill:#e6f4ff,stroke:#0050b3,color:#1f1f1f
    classDef proc      fill:#f0f5ff,stroke:#1d39c4,color:#1f1f1f
    classDef ref       fill:#fcffe6,stroke:#7cb305,color:#1f1f1f
    classDef score     fill:#fff0f6,stroke:#c41d7f,color:#1f1f1f
    classDef truth     fill:#f9f0ff,stroke:#531dab,color:#1f1f1f

    %% === Bulks → validated reference ===
    subgraph BULK["BULK LIBRARIES (4T1_11, F7_1_FACS, Fpp4)"]
        direction TB
        BPR["parsed_reads.arrow<br/>(read_id, sbc, umi, intbc_assigned)"]:::bulkInput
        BASM["assembled_debug.parquet<br/>(sbc, umi, transition, consensus_seq, _n_segments)"]:::bulkInput
    end

    BJOIN["08_per_intbc_reference.py:<br/>join on (sbc, umi)<br/>→ enrich each (umi, transition, consensus_seq) with intbc_assigned"]:::proc
    BCOUNT["aggregate per<br/>(intbc, transition, consensus_seq):<br/>count distinct UMIs supporting"]:::proc
    BFILT["reproducibility filter:<br/>keep entries with ≥3 UMIs<br/>of the same intbc in the same library<br/>(real biology vs stochastic chimera)"]:::proc
    BREF[("validated_per_intbc/<br/>per_intbc_entries.parquet<br/><br/>14,501 entries × 100 intBCs<br/>13,745 canonical-consec + 756 reproducible skips<br/>(e.g. META01→META04 with 42k UMIs of support)")]:::ref

    BPR --> BJOIN
    BASM --> BJOIN
    BJOIN --> BCOUNT
    BCOUNT --> BFILT
    BFILT --> BREF

    %% === SCs → per-(cell, intBC) score ===
    subgraph SC["SINGLE-CELL LIBRARIES (scc_6_6, s3_3c)"]
        direction TB
        SPR["parsed_reads.arrow<br/>(read_id, cbc, umi, intbc_assigned)"]:::scInput
        SSEG["intermediate/segments_debug.parquet<br/>(sbc, umi, transition, segment_seq)"]:::scInput
    end

    SJOIN["09_sc_against_per_intbc.py:<br/>join on (sbc, umi) → bring cbc + intbc_assigned<br/>onto each segment row"]:::proc
    SAGG["aggregate per<br/>(cbc, intbc_assigned, transition, segment_seq):<br/>count contributing reads → consensus_seq + n_reads<br/>per (cell, intBC, transition)"]:::proc
    SSCORE["per-(cell, intBC) score:<br/>• canonical_fraction = reads on consecutive transitions / total<br/>• validated_match_fraction = reads whose<br/>  (intbc, transition, consensus_seq)<br/>  ∈ BREF / total"]:::score
    SOUT[("bayes_chimera_sc_per_intbc/<br/>&lt;sample&gt;__sc_per_intbc_scored.parquet")]:::score

    SPR --> SJOIN
    SSEG --> SJOIN
    SJOIN --> SAGG
    SAGG --> SSCORE
    BREF --> SSCORE
    SSCORE --> SOUT

    %% === Validation against gold-standard cell-line truth ===
    subgraph VAL["GOLD-STANDARD VALIDATION"]
        direction TB
        VINTBC["10: build intbc → cell_line map<br/>(4T1: 30 unique intBCs<br/>F7: 70 intBCs in F7_1_FACS+Fpp4)"]:::truth
        VCELL["classify each top-10k cellBC by<br/>intBC-population dominance:<br/>4T1 / F7 / mixed / uninformative"]:::truth
        VLABEL["per (cell, intBC) consistency_status:<br/>CONSISTENT (intBC pop = cell pop)<br/>INCONSISTENT_cross_population<br/>cell_mixed / intbc_unknown"]:::truth
        VPR[("PR / ROC sweep:<br/>AUROC = 0.79 (s3_3c)<br/>vmf ≥ 0.3 = F1-optimal threshold")]:::truth
        VINTBC --> VCELL --> VLABEL --> VPR
    end

    BREF --> VINTBC
    SPR --> VCELL
    SOUT --> VPR

    %% === Downstream impact ===
    DOUT[("12: per-UMI annotation parquet<br/>= alleles_pl rows + (vmf, canonical_frac, n_reads)<br/><br/>vmf ≥ 0.3 → 95% allele retention,<br/>95% cell retention,<br/>~1 fewer (chimeric) intBC per cell")]:::score

    SOUT --> DOUT
```

## Reading the diagram

**Top half** — the validated reference is built once from the bulk libraries: each `(intbc, transition, consensus_seq)` is kept iff it appears in ≥3 distinct UMIs of the same intbc within the same bulk. The reproducibility filter is what distinguishes real biological deletions (every UMI of a deleted molecule's intBC carries the same skip pattern) from PCR chimeras (stochastic, scattered across UMIs).

**Middle half** — the SC libraries are aggregated to (cell, intBC, transition) and scored against the validated reference at sequence-content level (`validated_match_fraction`) and structural level (`canonical_fraction`). The score is per-(cell, intBC) pair, the natural unit for downstream filtering.

**Right side** — the validation pillar uses an independent ground truth (intBC population assignment of cells) to measure how well the chimera score discriminates cross-line contamination. AUROC = 0.79.

**Bottom** — the deliverable for downstream consumers: per-UMI annotation file ready to filter `alleles_pl` before cassiopeia tree building.
