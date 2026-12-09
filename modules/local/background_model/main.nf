//
// Create a Markov background model from the genome (RSAT)
//

process BACKGROUND_MODEL {
    tag "$meta.id"
    label 'process_single'

    container "docker://biocontainers/rsat:20240507_cv1"

    input:
    tuple val(meta), path(genome)

    output:
    tuple val(meta), path('dataset.ms'), emit: background

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    create-background-model \\
        -i $genome \\
        -o dataset.ms \\
        -markov 1 \\
        -out_format oligo-analysis
    """

    stub:
    """
    touch dataset.ms
    """
}
