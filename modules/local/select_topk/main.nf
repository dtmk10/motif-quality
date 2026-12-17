//
// Selecting top k motifs from CentriMo (reused from the reference pipeline).
//

process SELECT_TOPK {
    tag "$meta.id"

    publishDir "${params.outdir}/top_motifs", mode: 'copy', pattern: "*/*.eval"
    publishDir "${params.outdir}/top_motifs", mode: 'copy', pattern: "*/*.txt"
    publishDir "${params.outdir}/top_motifs", mode: 'copy', pattern: "*/*.meme"
    publishDir "${params.outdir}/top_motifs", mode: 'copy', pattern: "*/*.ft"
    publishDir "${params.outdir}/top_motifs", mode: 'copy', pattern: "*/*.id"

    input:
    tuple val(meta), path(centrimo_tsv), path(centrimo_txt), path(trimmed_motif), path(trim_values), path(sites_files), path(genome)

    output:
    tuple val(meta), path('**.ft'), path('**.meme'), path('**trim_values.txt'), path("**.id"), path("**.eval"), path(centrimo_txt), path(genome)

    script:
    def sites_files_arg = sites_files instanceof List ? sites_files.join(' ') : sites_files
    """
    select_top_k.py \
        --centrimo_tsv ${centrimo_tsv} \
        --dataset_id ${meta.id} \
        --genome ${meta.genome_version} \
        --tf ${meta.tf} \
        --number_motifs ${params.number_motifs} \
        --trimmed_motif ${trimmed_motif} \
        --sites_files ${sites_files_arg} \
        --trimmed_values ${trim_values}
    """
}
