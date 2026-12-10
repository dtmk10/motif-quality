#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Matrix quality evaluation pipeline - entry point
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Evaluates every motif from the TRANSFAC files listed in `samplesheet.csv`
    against their sample's foreground sequences and BiasAway background. For each
    motif, the pipeline extracts sequences (when needed), builds a background
    model from foreground + BiasAway sequences, trims the matrix and runs RSAT
    matrix-quality. One HTML synthesis report is published per motif and analysis
    variant under `<sample_id>/<motif>/`.

    Usage:
        nextflow run main.nf -params-file params.yaml -resume
----------------------------------------------------------------------------------------
*/

include { MATRIX_QUALITY_EVAL } from './workflows/matrix_quality.nf'

workflow {
    // Run the single top-level workflow; all inputs come from `params`.
    MATRIX_QUALITY_EVAL()
}
