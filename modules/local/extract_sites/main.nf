//
// Extract motif sites from a per-motif RSAT `.ft` file and trim them with the
// matching per-motif trim values. Adapted from the reference EXTRACT_SITES
// module; the reference's unused `meme` and `centrimo_sites` inputs are omitted
// because this pipeline feeds one already-split motif at a time.
//

process EXTRACT_SITES {
    tag "$meta.id"
    publishDir "${params.outdir}/motif_sites", mode: 'copy', pattern: "*.bed"

    input:
    tuple val(meta), path(ft), path(trim_values), path(genome)

    output:
    tuple val(meta), path('*.bed'), path(genome)

    script:
    """
    extract_motif_sites.R \
       -s ${ft} \
       -t ${trim_values} \
       -g ${meta.genome_version} \
       -o ${meta.id}-${meta.motif_id}.bed
    """
}
