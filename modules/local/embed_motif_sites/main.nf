//
// Re-attach trimmed motif sites to the trimmed TRANSFAC matrix.
//
// The reference trimming module (convert-matrix --trim) drops the TRANSFAC BS
// site lines, which prevents RSAT matrix-quality from computing matrix-site
// distributions and running k-fold cross-validation. The trimmed site
// sequences are already produced by EXTRACT_SITES -> GETFASTA_SITES and
// published under results/motif_sites/. This module embeds those sequences back
// into the trimmed matrix before matrix-quality is run.
//

process EMBED_MOTIF_SITES {
    tag "$meta.id ${meta.motif_id}"
    label 'process_single'

    input:
    tuple val(meta), path(trimmed_motif), path(sites_fasta)

    output:
    tuple val(meta), path("${meta.id}/trimmed/${meta.motif_id}.tf"), emit: matrix
    path 'versions.yml', emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    mkdir -p ${meta.id}/trimmed

    embed_motif_sites.py \\
        -m ${trimmed_motif} \\
        -s ${sites_fasta} \\
        -o ${meta.id}/trimmed/${meta.motif_id}.tf

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version 2>&1 | sed 's/^Python //')
    END_VERSIONS
    """
}
