//
// Concatenate the foreground (NarrowPeaks) sequences and the BiasAway-generated
// background sequences into a single FASTA used to build the RSAT background
// model.
//

process COMBINE_BACKGROUND {
    tag "$meta.id"
    label 'process_single'

    container "docker://cbgr/jaspar_curation_base:0.9.1"

    input:
    tuple val(meta), path(peaks_fasta), path(biasaway_fasta)

    output:
    tuple val(meta), path('combined_background.fa'), emit: fasta
    path 'versions.yml', emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    cat ${peaks_fasta} ${biasaway_fasta} > combined_background.fa

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        coreutils: \$(cat --version 2>/dev/null | head -n 1 || echo "unknown")
    END_VERSIONS
    """

    stub:
    """
    touch combined_background.fa
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        coreutils: stub
    END_VERSIONS
    """
}
