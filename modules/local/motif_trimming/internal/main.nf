// 
// Trimming of the motifs
//

process MOTIF_TRIMMING_INTERNAL {
    tag "$meta.id"
    label "process_long"

    input:
    tuple val(meta), path(discovered_motif), path(sites_files), path(summits), path(genome), path(chrom_sizes), val(input_format), val(out_format)

    output:
    tuple val(meta), path('trimmed_motif.*'), path('trim_values.tsv'), path(sites_files), path(summits), path(genome), path(chrom_sizes)  , emit: trimmed_motif

    when:
    sites_files.size() > 0

    script:
    """
    convert-matrix \
        -i $discovered_motif \
        --from ${input_format} --to ${out_format} \
        --trim TRUE \
        --IC_threshold ${params.trim_threshold} \
        --spike_IC_threshold ${params.trim_spike_threshold} \
        --trim_values_output trim_values.tsv \
        --output_file trimmed_motif.${out_format}
    """
}
