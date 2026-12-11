#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Motif discovery + matrix quality evaluation pipeline - entry point
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Starts from NarrowPeaks, forks the JASPAR curation pipeline up to motif
    selection (discovery + trimming), and evaluates every discovered motif with
    RSAT matrix-quality. One HTML report is published per motif and analysis
    variant under `<dataset_id>/<motif>/`.

    Usage:
        nextflow run main.nf -params-file params.yaml -resume
----------------------------------------------------------------------------------------
*/

include { MOTIF_DISCOVERY_MATRIX_QUALITY } from './workflows/motif_discovery_matrix_quality.nf'

workflow {
    MOTIF_DISCOVERY_MATRIX_QUALITY()
}
