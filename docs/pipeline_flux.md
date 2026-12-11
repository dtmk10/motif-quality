# Pipeline data flux

Current top-level workflow: `MOTIF_DISCOVERY_MATRIX_QUALITY`
(`workflows/motif_discovery_matrix_quality.nf`).

The pipeline starts from a NarrowPeak mapping table, forks the reference JASPAR
curation pipeline up to motif discovery + trimming, and replaces motif selection
with RSAT `matrix-quality`. Every discovered motif is evaluated twice: on the
untrimmed matrix (with its native `BS` sites) and on the trimmed matrix (with the
trimmed `.sites` re-attached).

```mermaid
flowchart TD
    %% ------------------------------------------------------------------
    %% Inputs
    %% ------------------------------------------------------------------
    subgraph INPUTS["1. Inputs"]
        MAP["mapping.tsv<br/>Batch_name, Peaks, Genome_fasta,<br/>Chrom_sizes, Dataset_ID, Background_pool, ..."]
        POOL["Background pool<br/>mapping.tsv: Background_pool<br/>(e.g. data/backgrounds/mm10_100bp)"]
        GENOME["Genome FASTA + chrom.sizes<br/>mapping.tsv: Genome_fasta, Chrom_sizes"]
    end

    %% ------------------------------------------------------------------
    %% Mapping validation / internal input channel
    %% ------------------------------------------------------------------
    subgraph PREP["2. Mapping validation"]
        IIP["INITIAL_INPUT_PEAKS<br/>Peaks column -> peak files"]
        SC["SANITY_CHECKS<br/>correct/wrong internal/external TSV<br/>format_warnings.log"]
        II["INPUT_INT<br/>meta = Batch_name-Dataset_ID<br/>[meta, peak, genome, chrom.sizes]"]
    end

    %% ------------------------------------------------------------------
    %% Discovery
    %% ------------------------------------------------------------------
    subgraph DISCOVERY["3. Peak pre-processing + motif discovery"]
        ES["EXTRACT_SUMMITS<br/>peak_summit.bed"]
        SL["SLOP_SMALL<br/>+/- peak_window_small bp"]
        GF["GETFASTA_SMALL<br/>small-window peak FASTA (foreground)"]
        RSAT["RSAT_MOTIF_DISCOVERY<br/>peak-motifs"]
    end

    %% ------------------------------------------------------------------
    %% Trimming + per-motif splitting
    %% ------------------------------------------------------------------
    subgraph TRIM["4. Reference trimming + per-motif split"]
        TRIMPROC["MOTIF_TRIMMING_INTERNAL<br/>convert-matrix --trim<br/>trim_threshold / trim_spike_threshold"]
        SPLITU["SPLIT_MOTIFS_UNTRIMMED<br/>one .tf per motif"]
        SPLITT["SPLIT_MOTIFS_TRIMMED<br/>one .tf per motif"]
        SPLITS["SPLIT_MOTIF_SITES<br/>one .ft + *_trim_values per motif"]
    end

    %% ------------------------------------------------------------------
    %% Site extraction + embedding
    %% ------------------------------------------------------------------
    subgraph SITES["5. Trimmed site extraction + re-attachment"]
        XS["EXTRACT_SITES<br/>trimmed site BED"]
        GFS["GETFASTA_SITES<br/>trimmed site FASTA"]
        EMB["EMBED_MOTIF_SITES<br/>re-insert BA/BS block"]
    end

    %% ------------------------------------------------------------------
    %% Background model
    %% ------------------------------------------------------------------
    subgraph BG["6. Background"]
        BA["BIASAWAY<br/>biasaway g"]
        CB["COMBINE_BACKGROUND<br/>foreground + BiasAway"]
        BM["BACKGROUND_MODEL<br/>create-background-model"]
    end

    %% ------------------------------------------------------------------
    %% Evaluation
    %% ------------------------------------------------------------------
    subgraph EVAL["7. matrix-quality"]
        MQ["MATRIX_QUALITY<br/>untrimmed + trimmed"]
        OUT["results/matrix_quality/&lt;dataset&gt;/&lt;motif&gt;/<br/>untrimmed/ and trimmed/<br/>HTML report + tables/figures"]
    end

    %% ---------------------------- Input -> mapping validation
    MAP --> IIP
    IIP -->|peaks| SC
    MAP --> SC
    SC -->|correct_internal.tsv| II
    II -->|meta, peak, genome, chrom.sizes| ES

    %% ---------------------------- Discovery
    ES -->|peak_summit.bed| SL
    GENOME --> SL
    SL -->|small window .bed| GF
    GENOME --> GF
    GF -->|foreground .fa| RSAT

    %% ---------------------------- Discovery outputs
    RSAT --> DISC["&lt;dataset&gt;_motifs_discovered.tf<br/>TRANSFAC + native BS sites"]
    RSAT --> FT["results/**.ft<br/>per-algorithm site records"]
    RSAT --> ZIP["&lt;dataset&gt;_archive.zip<br/>published to results/rsat"]
    RSAT --> RSATDIR["&lt;dataset&gt;_peak-motifs/ folder<br/>summits + genome + chrom.sizes"]

    %% ---------------------------- Prepared discovery inputs
    RSATDIR --> PREPOUT["PREPARE_DISCOVERY_OUTPUT"]
    GF --> PREPOUT
    PREPOUT --> PREPFILES["results/prepared/&lt;dataset&gt;/<br/>&lt;dataset&gt;_test.fasta<br/>&lt;dataset&gt;_motifs_discovered.tf"]

    %% ---------------------------- Trimming
    DISC --> TRIMPROC
    FT --> TRIMPROC
    TRIMPROC --> TRIMMED["trimmed_motif.tf<br/>no BS site lines"]
    TRIMPROC --> TRIMVALS["trim_values.tsv"]
    TRIMPROC -->|sites_files pass-through| SPLITS

    DISC --> SPLITU
    SPLITU --> UMOTIF["per-motif untrimmed .tf<br/>with BS sites"]

    TRIMMED --> SPLITT
    SPLITT --> TMOTIF["per-motif trimmed .tf<br/>without BS sites"]

    %% ---------------------------- Sites
    SPLITS -->|per-motif .ft + *_trim_values| XS
    XS --> BED["results/motif_sites/&lt;dataset&gt;-&lt;motif&gt;.bed"]
    BED --> GFS
    GENOME --> GFS
    GFS --> SITEFA["results/motif_sites/&lt;dataset&gt;-&lt;motif&gt;.sites"]

    TMOTIF --> EMB
    SITEFA --> EMB
    EMB --> EMOTIF["results/prepared/&lt;dataset&gt;/trimmed/&lt;motif&gt;.tf<br/>trimmed matrix + restored BS sites"]

    %% ---------------------------- Background
    GF --> BA
    POOL --> BA
    BA --> BAFA["biasaway_background.fa"]
    GF --> CB
    BAFA --> CB
    CB --> COMBFA["combined_background.fa"]
    COMBFA --> BM
    BM --> MS["dataset.ms<br/>oligo-analysis Markov model"]

    %% ---------------------------- Evaluation
    UMOTIF --> MQ
    EMOTIF --> MQ
    GF -->|peaks_fasta| MQ
    BAFA -->|biasaway_fasta| MQ
    MS -->|background model| MQ
    MQ --> OUT

    %% ---------------------------- Styling
    classDef file fill:#eef5ff,stroke:#4a78b5,color:#10233f;
    classDef proc fill:#fff4e0,stroke:#c8892a,color:#3d2a0a;
    classDef report fill:#e8f8ec,stroke:#2f8f4e,color:#0f3019;
    class MAP,POOL,GENOME,DISC,FT,ZIP,RSATDIR,PREPFILES,TRIMMED,TRIMVALS,UMOTIF,TMOTIF,BED,SITEFA,EMOTIF,BAFA,COMBFA,MS file;
    class IIP,SC,II,ES,SL,GF,RSAT,TRIMPROC,SPLITU,SPLITT,SPLITS,XS,GFS,EMB,BA,CB,BM,PREPOUT,MQ proc;
    class OUT report;
```

## Data artifacts by stage

| Stage | Main artifacts | Published under |
| --- | --- | --- |
| Mapping validation | `correct_internal.tsv`, `wrong_internal.tsv`, `correct_external.tsv`, `wrong_external.tsv`, `format_warnings.log` | `results/sanity_checks/` |
| Peak pre-processing | `peak_summit.bed`, small-window `.bed`, small-window peak `.fa` (foreground) | work directory only |
| Motif discovery | `<dataset>_peak-motifs/`, `<dataset>_motifs_discovered.tf` (with `BS`), `results/**.ft` | `results/rsat/` (archive zip) |
| Prepared inputs | `<dataset>_test.fasta`, `<dataset>_motifs_discovered.tf` | `results/prepared/<dataset>/` |
| Trimming / splitting | per-motif trimmed/untrimmed `.tf`, `trim_values.tsv`, per-motif `.ft` | work directory only |
| Trimmed sites | `<dataset>-<motif>.bed`, `<dataset>-<motif>.sites` | `results/motif_sites/` |
| Embedded trimmed matrices | `<motif>.tf` with restored `BA`/`BS` block | `results/prepared/<dataset>/trimmed/` |
| Background | `biasaway_background.fa`, `combined_background.fa`, `dataset.ms` | work directory only |
| Evaluation | HTML synthesis report + `mq_out_*` tables/figures per motif and variant | `results/matrix_quality/<dataset>/<motif>/{untrimmed,trimmed}/` |

## Notes

- `meta.id` is always `<Batch_name>-<Dataset_ID>`; per-motif records add
  `meta.motif_id` and `meta.analysis` (`untrimmed` / `trimmed`).
- `MATRIX_QUALITY` runs 5-fold CV when the matrix has at least 5 unique `BS`
  sequences, otherwise it falls back to `-no_cv`. Reference trimming can collapse
  a motif to one repeated core, so some trimmed motifs legitimately have no CV
  artifacts (for example `positions_6nt` in the BANP datasets).
- Untrimmed records keep the native RSAT `BS` sites; trimmed records use the
  `.sites` FASTA extracted from the trimmed site BED. If no `.sites` FASTA exists
  for a motif, `EMBED_MOTIF_SITES` is skipped and the site-less trimmed matrix is
  evaluated as-is.
- Permutation scores and CV fold ordering are stochastic; matrix values and score
  tables are reproducible for the same inputs.
