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

The current state of the pipeline takes as an input the following arguments in evaluate_matrix.sh:
- Genus and Species as registered in NCBI (e.g "Arabidopsis thaliana")
- Assembly of a genome in a FASTA file (expected from the motif-curation pipeline)
- NarrowPeaks file that is going to be evaluated agains the motif.
- Motif or list of motif as extracted from the RSAT output (registering the peaks where it is found)

All_upstream_regions fetched from TSS in a window (-1000, +200) gathered from the annotations are going to be evaluated against the motif as well.

**Missing: Motif trimming, exploratory analysis of results with same length motifs**