# JASPAR motif quality, assessment and orthogonal evidence search pipeline #
Last updated: 11-12-2026

### Table of Contents ###

- Summary
    - Discovery and trimming
    - Matrix-quality
- Pipeline requirements and software
    - Mapping file
    - Configuration file (params.yaml)
- Running the pipeline
- Pipeline output
    - Output directory structure
- Generated FlowChart
- Repository layout

### Summary ###

[JASPAR](https://jaspar.elixir.no/) is an open-access database of curated, non-redundant transcription factor (TF)-binding profiles stored as position frequency matrices (PFMs) for TFs across multiple species in different taxonomic groups.

The curated motifs generated using JASPAR_curation_pipeline (referred to as internal motifs) are the ones being assessed in this pipeline. In this workflow they are evaluated after discovery with three tools: matrix-quality from RSAT, motif-ranking quantifying the effect size of CentriMo outputs, and %GC concordance. **This fork currently implements matrix-quality only**; motif-ranking and %GC concordance are planned and are not yet wired into the workflow.

#### A. Discovery and trimming

Starting from a set of coordinates in `.narrowPeak` format (e.g., derived from ChIP-seq or ChIP-exo experiments), the pipeline launches four motif discovery algorithms with RSAT peak-motifs: `oligos`, `dyads`, `positions`, and `local_words`. Depending on the data, a configured algorithm may report no motifs (for example, `local_words` produced no motifs for the BANP datasets).

After motif discovery, motifs are duplicated to separate them into two groups: trimmed and untrimmed.

All processes including discovery and trimming are reused from JASPAR_curation_pipeline JASPAR2026 except for those explicitly stated and explained in this file.

#### B. Matrix-quality

RSAT `matrix-quality` evaluates whether the binding sites predicted by a motif are better supported by the sequence set of interest or a related set of sequences from the same genome than by a background set. It reports metrics such as the weight score distribution, Normalized Weight Difference (NWD), and Sensitivity vs FPR.

In this pipeline fork, every motif discovered by RSAT peak-motifs is evaluated twice:

- **untrimmed**: the discovered TRANSFAC matrix, keeping the native `BS` site lines.
- **trimmed**: the matrix produced by `convert-matrix --trim`, with the trimmed site sequences re-attached by `EMBED_MOTIF_SITES` so that k-fold cross-validation can still be computed by matrix-quality.

For each motif and variant, `MATRIX_QUALITY` takes the following arguments:

- **foreground**: the small-window peak FASTA used for motif discovery.
- **background**: the BiasAway GC-matched FASTA.
- **background model**: the RSAT mononucleotide (order-1) Markov model built from foreground + background sequences.
- Flagging to do 10 permutations for peaks and 10 for background.
- Flagging to create NWD plots for both sequence sets.
- Flagging to perform 5-fold cross-validation when the matrix has at least 5 unique `BS` sequences; otherwise no cross-validation is applied.

The main result is one self-contained HTML report per motif and variant (`<dataset_id>__<motif_id>_<untrimmed|trimmed>_synthesis.html`), linking all plots produced from the tables in the same folder. The key report files are:

| File | Content |
| --- | --- |
| `*_synthesis.html` | Main report; links to all tables and figures below. |
| `mq_out_matrix.tf` / `mq_out_matrix.tab` | Matrix actually evaluated. |
| `mq_out_matrix_info.txt` | Matrix metadata. |
| `mq_out_nwd_*` | NWD comparison tables and plots. |
| `mq_out_scan_*_score_distrib.tab` | Score distributions for peaks, background, permutations, and matrix sites. |
| `mq_out_matrix_sites_cv_5-fold.tab` | Per-fold matrix-site scores. |
| `mq_out_partial_matrices_cv_5-fold.tf` | Matrices trained on each cross-validation fold. |
| `mq_out_test_sites_*.fasta` | Held-out sites for each cross-validation fold. |

If a matrix has fewer than five unique `BS` sites (for example, `positions_6nt` in the BANP datasets), the report still contains the score tables but no cross-validation files; `MATRIX_QUALITY` then runs with `-no_cv`.

### Pipeline requirements and software

Developed on:
- Nextflow 26.10.7 (modern DSL2 with the strict syntax parser; Nextflow 25.10+ is recommended)
- Apptainer 1.5.4
- Docker 29.9.2

A container runtime (Apptainer/Singularity or Docker) is required. Per-process container assignments are defined in [conf/modules.config](conf/modules.config); an overview of the container images is available in [containers/README.md](containers/README.md).

The repository does not contain the input data. Genome FASTA files, chromosome sizes, peak files, and background pools must be provided locally and referenced from the mapping file. The `data/`, `results/`, and `work/` directories are excluded by `.gitignore`; only `mapping.tsv` is shipped as an example.

#### A. Mapping file

To run this pipeline, a `mapping_file` is required. It is a tab-delimited file with one row per dataset and the following columns:

| # | Column | Description |
| --- | --- | --- |
| 1 | `Batch_name` | Name of the collection the dataset comes from (e.g. ReMap, GTRD). Used to group datasets and build a curation table for the discovered motifs. |
| 2 | `Peaks` | Path to the ChIP-seq/exo peaks in `.narrowPeak` format. **Must be the second column** (read by the sanity checks). Follow the [established .narrowPeak format](http://genome.ucsc.edu/FAQ/FAQformat.html#format12). |
| 3 | `Organism` | Organism name. |
| 4 | `Taxon` | Taxon name. |
| 5 | `Taxon_ID` | NCBI taxon ID. |
| 6 | `Data` | Data type (e.g. ChIP-seq, ChIP-exo, DAP-seq, PBM). |
| 7 | `Source` | PubMed ID of the reference associated with the dataset. |
| 8 | `Genome_version` | Genome assembly name. |
| 9 | `Genome_fasta` | Path to the genome FASTA. |
| 10 | `Chrom_sizes` | Path to the chromosome sizes file. |
| 11 | `TF` | Transcription factor name. |
| 12 | `Dataset_ID` | Unique dataset identifier. |
| 13 | `Background_pool` | Background sequence pool used by BiasAway. During development, 100 bp genome sequences from the [Zenodo record 3923866](https://zenodo.org/records/3923866) were used. The path may point to a directory containing a `100bp/` subdirectory or to a `.tar.gz` archive; `background_sequence_length` must match the selected subdirectory name. |

The pipeline identifier `meta.id` is built as `<Batch_name>-<Dataset_ID>` and is used for the output folder names.

Example row (fields separated by tabs):

```text
BANP	/data/peaks/BANP-I5.narrowPeak	Mus musculus	Mus	10090	ChIP-seq	12345678	mm10	/data/mm10.fa	/data/mm10.chrom.sizes	BANP	BANP-I5	/data/backgrounds/mm10_100bp
```

#### B. Configuration file (params.yaml)

All pipeline parameters reside in [params.yaml](params.yaml). Defaults are also declared in [nextflow.config](nextflow.config), so the pipeline can run without a params file, but every value in `params.yaml` takes precedence. Any parameter can also be overridden on the command line.

Remember to launch from the repository root or use an absolute path.

The following variables can be set or changed in [params.yaml](params.yaml):

**1. Input and output**

| Parameter | Default | Description |
| --- | --- | --- |
| `mapping_file` | `mapping.tsv` | Tab-delimited mapping file, one row per dataset (see above). |
| `outdir` | `results` | Directory where all published results are written. |
| `publish_dir_mode` | `copy` | How published files are staged in `outdir` (`copy`, `symlink`, `rellink`, ...). |

**2. Peak pre-processing**

| Parameter | Default | Description |
| --- | --- | --- |
| `peak_window_small` | `50` | Window (bp) added on each side of the peak summit for motif discovery. |
| `peak_window_big` | `250` | Window (bp) added on each side of the peak summit for CentriMo centrality. |

**3. Motif discovery**

| Parameter | Default | Description |
| --- | --- | --- |
| `peakmotifs_disco` | `oligos,dyads,positions,local_words` | Comma-separated discovery algorithms. |
| `peakmotifs_disco_nb_motifs` | `3` | Number of motifs reported per algorithm. |
| `peakmotifs_disco_min_oligo` | `6` | Minimum oligonucleotide length. |
| `peakmotifs_disco_max_oligo` | `7` | Maximum oligonucleotide length. |
| `peakmotifs_class_interval` | `25` | Positional class interval (bp) for `positions`. |
| `peakmotifs_tasks` | `purge,seqlen,composition,disco,merge_motifs,split_motifs,timelog,archive,synthesis` | Peak-motifs tasks to run. |

**4. Motif trimming**

| Parameter | Default | Description |
| --- | --- | --- |
| `trim_threshold` | `0.3` | Information-content threshold (0–1) for trimming low-information matrix edges. |
| `trim_spike_threshold` | `0.6` | Information-content threshold (0–1) for removing isolated high-information spikes before edge trimming. |

**5. CentriMo selection and curation table**

| Parameter | Default | Description |
| --- | --- | --- |
| `number_motifs` | `3` | Number of top CentriMo-selected motifs retained per dataset. |
| `curated_motifs_table` | `""` (empty) | Optional CSV with a `curation_id` column. When empty, `is_curation_selected` is written as `NA`. |

**6. BiasAway background**

| Parameter | Default | Description |
| --- | --- | --- |
| `background_sequence_length` | `100` | Background sequence length taken from the pool; matches the `100bp/` directory. |
| `biasaway_nfold` | `1` | Number of background sequences generated per foreground sequence. |
| `biasaway_random_seed` | `42` | Seed for reproducible background selection. |

**7. Resource ceilings**

| Parameter | Default | Description |
| --- | --- | --- |
| `max_memory` | `28.GB` | Maximum memory a single task may request. |
| `max_cpus` | `24` | Maximum CPUs a single task may request. |
| `max_time` | `10.day` | Maximum wall-clock time a single task may request. |

### Running the pipeline

From the repository root:

```bash
nextflow run main.nf -params-file params.yaml -resume
```

Use `-preview` to validate channel wiring without executing tasks.

Default resource requests are 6 GB and 1 CPU per task, with at most 3 tasks running in parallel (`conf/base.config`). Individual tasks may request more on retry, up to `max_memory`, `max_cpus`, and `max_time`.

### Pipeline output

#### Output directory structure

The tree below illustrates the results folder structure. Results for trimmed and untrimmed motifs are separated by dataset and by motif id.

```text
results/
├── sanity_checks/
├── rsat/
├── prepared/
│   └── <dataset_id>/
│       ├── <dataset_id>_test.fasta
│       ├── <dataset_id>_motifs_discovered.tf
│       ├── trimmed/
│       │   └── <motif_id>.tf
│       └── ...
├── motif_sites/
│   ├── <dataset_id>-<motif_id>.bed
│   └── <dataset_id>-<motif_id>.sites
├── matrix_quality/
│   └── <dataset_id>/
│       └── <motif_id>/
│           ├── untrimmed/
│           │   └── <dataset_id>__<motif_id>_untrimmed_synthesis.html
│           └── trimmed/
│               └── <dataset_id>__<motif_id>_trimmed_synthesis.html
├── central_enrichment/
├── top_motifs/
│   └── <dataset_id>-<genome_version>-<tf>/
├── motifs_and_logos/
│   └── <dataset_id>-<motif_id>.jaspar
├── matrix_quality_summary/
│   └── <dataset_id>/
│       ├── trimmed/
│       │   ├── <dataset_id>_trimmed_matrix_quality.tsv
│       │   └── <dataset_id>_trimmed_metrics.png
│       └── untrimmed/
│           ├── <dataset_id>_untrimmed_matrix_quality.tsv
│           └── <dataset_id>_untrimmed_metrics.png
└── pipeline_info/
```

| Directory | Content |
| --- | --- |
| `sanity_checks/` | Mapping validation reports (`correct_internal.tsv`, `wrong_internal.tsv`, `format_warnings.log`). |
| `rsat/` | Per-dataset RSAT `peak-motifs` archive (`<dataset_id>_archive.zip`) and related outputs. |
| `prepared/` | Discovery inputs per dataset (`<dataset_id>_test.fasta`, `<dataset_id>_motifs_discovered.tf`) and `trimmed/<motif_id>.tf` matrices with re-embedded `BA`/`BS` sites. |
| `motif_sites/` | Trimmed site coordinates (`.bed`) and sequences (`.sites`) per motif. |
| `matrix_quality/` | One folder per dataset/motif, split into `untrimmed/` and `trimmed/` reports (see above). |
| `central_enrichment/` | CentriMo enrichment tables and site-count files per dataset. |
| `top_motifs/` | Top `number_motifs` motifs selected from CentriMo per dataset (`.ft`, `.meme`, `.id`, `.eval`, trim values). |
| `motifs_and_logos/` | Forward and reverse-complement JASPAR matrices and SVG logos for every trimmed motif. |
| `matrix_quality_summary/<dataset_id>/<trimmed\|untrimmed>/` | Per-dataset, per-analysis `<dataset_id>_<analysis>_matrix_quality.tsv` metrics table and `<dataset_id>_<analysis>_metrics.png` summary plot. |
| `pipeline_info/` | Nextflow execution report, timeline, trace, and DAG. |

The main matrix-quality entry point is `<dataset_id>__<motif_id>_<untrimmed|trimmed>_synthesis.html`; each report links the tables and figures in the same folder.

### Generated FlowChart

```mermaid
flowchart TD
    %% ------------------------------------------------------------------
    %% Inputs
    %% ------------------------------------------------------------------
    subgraph INPUTS["1. Inputs"]
        MAP["mapping.tsv<br/>Batch_name, Peaks, Genome_fasta,<br/>Chrom_sizes, Dataset_ID, Background_pool"]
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

### Repository layout

```text
.
├── main.nf
├── nextflow.config
├── params.yaml
├── mapping.tsv
├── workflows/
├── subworkflows/
├── modules/
│   └── local/
├── bin/
├── conf/
├── containers/
├── docs/
└── data/            # not tracked
```

| Path | Content |
| --- | --- |
| `main.nf` | Pipeline entry point. |
| `nextflow.config` / `params.yaml` | Default parameters and per-module configuration. |
| `mapping.tsv` | Example dataset mapping file (see the Mapping file section). |
| `workflows/` | Top-level workflow wiring (`motif_discovery_matrix_quality.nf`). |
| `subworkflows/` | Reusable input and mapping-validation subworkflows. |
| `modules/local/` | Pipeline-specific Nextflow modules (discovery, trimming, site extraction, embedding, BiasAway, matrix-quality, ...). |
| `bin/` | Helper Python scripts called by the modules. |
| `conf/` | `base.config` (resources) and `modules.config` (containers, labels, publishing). |
| `containers/` | Container image recipes and the container overview. |
| `docs/` | Additional documentation, including `pipeline_flux.md`. |
| `data/` | Local input data; not tracked by git. |
