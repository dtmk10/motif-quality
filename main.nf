#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Motif discovery + matrix quality evaluation pipeline - entry point
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Starts from NarrowPeaks, forks the JASPAR curation pipeline up to CentriMo
    top-motif selection and logo generation, and evaluates every discovered
    motif with RSAT matrix-quality. One HTML report is published per motif and
    analysis variant under `<dataset_id>/<motif>/`, and one metrics table/plot
    per dataset under `results/<dataset_id>/`.

    Usage:
        nextflow run main.nf -params-file params.yaml -resume
----------------------------------------------------------------------------------------
*/

include { MOTIF_DISCOVERY_MATRIX_QUALITY } from './workflows/motif_discovery_matrix_quality.nf'

workflow {
    MOTIF_DISCOVERY_MATRIX_QUALITY()
}
