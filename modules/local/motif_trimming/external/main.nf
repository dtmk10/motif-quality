// 
// Trimming of the motifs
//

process MOTIF_TRIMMING {
    tag "${meta.motif_id ?: meta.id}"
    label "process_long"

    input:
    tuple val(meta), path(discovered_motif), val(input_format), val(out_format)

    output:
    tuple val(meta), path('trimmed_motif.*'), path('trim_values.tsv')   , emit: trimmed_motif

    script:
    """
    convert-matrix \
        -i $discovered_motif \
        --from ${input_format} --to ${out_format} \
        --trim TRUE \
        --IC_threshold ${params.motif_trim_threshold} \
        --spike_IC_threshold ${params.motif_trim_spike_threshold} \
        --trim_values_output trim_values.tsv \
        --output_file trimmed_motif.${out_format}
    """

    stub:
    """
    touch trimmed_motif.${out_format} trim_values.tsv
    """
}
