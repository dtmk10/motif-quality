#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Matrix quality evaluation pipeline - entry point
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Evaluates every motif from a TRANSFAC file against a set of peak regions and
    against TSS-proximal upstream regions. For each motif, the pipeline downloads
    genome annotations, extracts sequences, trims the matrix and runs RSAT
    matrix-quality. One HTML synthesis report is published per motif.

    Usage:
        nextflow run main.nf -params-file params.yaml -resume
----------------------------------------------------------------------------------------
*/

include { MATRIX_QUALITY_EVAL } from './workflows/matrix_quality.nf'

workflow {
    // Run the single top-level workflow; all inputs come from `params`.
    MATRIX_QUALITY_EVAL()
}
