# JASPAR motif quality, assesment and orthogonal evidence search pipeline #
Last updated: 18-11-2026

### Table of Contents ###

- Summary
- Metrics
    - RSAT matrix-quality
    - motif-ranking
    - %GC concordance

### Summary ###

[JASPAR](https://jaspar.elixir.no/) is an open-access database of curated, non-redundant transcription factor (TF)-binding profiles stored as position frequency matrices (PFMs) for TFs across multiple species in different taxonomic groups.

The curated motifs generated using JASPAR_curation_pipeline (referred as internal motif). Are the ones being assesed in this pipeline. Those are evaluated in this pipeline by using 3 different tools: matrix-quality from RSAT, motif-ranking quantifying the effect size of CentriMo outputs and %GC concordance, computed using a standalone self-made module.

### Matrix-quality ###

WIP

Run the Nextflow pipeline with:

```bash
nextflow run main.nf -params-file params.yaml -resume
```

Inputs are defined in the `samplesheet.csv` referenced by `params.yaml`. Each row
describes one sample:
- `sample_id`: name used for the published result folder
- `genome_fasta`: genome assembly FASTA (used when foreground sequences must be extracted)
- `peaks_narrowpeak`: NarrowPeaks file evaluated against the motifs
- `foreground_fasta`: alternative ready-made foreground FASTA (e.g. an RSAT peak-motifs `*_test.fasta`)
- `motifs_transfac`: motif collection as extracted from the RSAT output (including the sites used for 5-fold cross-validation)
- `background_pool`: precomputed BiasAway 100 bp pool (directory or tarball)

A sample supplies either `genome_fasta` + `peaks_narrowpeak` or a `foreground_fasta`. The current samplesheet runs the Arabidopsis bZIP59 dataset (TAIR10 pool) and the Mus musculus BANP datasets BANP-I5 to BANP-I10 (mm10 pool).

A GC-distribution-matched background is generated from the foreground sequences with BiasAway (`biasaway g`), using the 100 bp precomputed background pool from Zenodo record 3923866. The foreground sequences and the BiasAway background are concatenated to build the RSAT background model, and the BiasAway background is evaluated against the motif as the secondary sequence set.

Results are written to `results/matrix_quality/<sample_id>/<motif>/` with `untrimmed/` and `trimmed/` subfolders. Each subfolder contains a self-contained HTML synthesis report and every table it references.