//
// Create motif logos and JASPAR matrices from one MEME motif (reused from the
// reference pipeline; only unused input fields were removed).
//

process MATRIX_LOGOS_INT {
    tag "$meta.id"

    input:
    tuple val(meta), path(meme)

    output:
    tuple val(meta), path('logos/*.svg'), emit: logos
    tuple val(meta), path('*.jaspar'), emit: pwm_jaspar

    script:
    """
    convert-matrix \
        -i ${meme} \
        --from meme \
        --to jaspar \
        --output_file ${meta.id}-${meta.motif_id}.jaspar \
        --logos TRUE \
        --rc TRUE
    """
}
