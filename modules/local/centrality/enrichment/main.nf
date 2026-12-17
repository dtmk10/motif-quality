//
// Central enrichment with CentriMo (reused from the reference pipeline).
//

process CENTRAL_ENRICHMENT {
    tag "$meta.id"

    publishDir "${params.outdir}/central_enrichment", mode: 'copy', pattern: "*centrimo.tsv"
    publishDir "${params.outdir}/central_enrichment", mode: 'copy', pattern: "*.ft"
    publishDir "${params.outdir}/central_enrichment", mode: 'copy', pattern: "*.txt"

    input:
    tuple val(meta), path(trimmed_motif), path(trim_values), path(sites_files), path(genome), path(extended_peak_long)

    output:
    tuple val(meta), path('*_centrimo.tsv'), path('*_site_counts.txt'), path(trimmed_motif), path(trim_values), path(sites_files), path(genome)

    script:
    """
    centrimo ${extended_peak_long} ${trimmed_motif} --ethresh 1000
    mv centrimo_out/centrimo.tsv ${meta.id}_centrimo.tsv
    mv centrimo_out/site_counts.txt ${meta.id}_site_counts.txt
    """
}
