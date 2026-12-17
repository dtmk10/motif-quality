//
// Convert one TRANSFAC motif matrix into MEME format for logo generation.
//

process TRANSFAC2MEME {
    tag "$meta.id"

    input:
    tuple val(meta), path(motif_transfac)

    output:
    tuple val(meta), path('motif.meme'), emit: meme

    script:
    """
    transfac2meme ${motif_transfac} > motif.meme
    """
}
