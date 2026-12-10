//
// Generate a GC-distribution-matched background from the BiasAway background
// pool (BiasAway subcommand `g`, mononucleotide distribution matching).
//
// The background pool may be supplied either as a pre-extracted directory or
// as the original tarball. Both contain one directory per sequence length
// (e.g. `100bp/`) with the precomputed `bg_bin_*.txt` files expected by
// `biasaway g --bgdirectory`.
//

process BIASAWAY {
    tag "$meta.id"
    label 'process_single'

    container "quay.io/biocontainers/biasaway:3.3.0--py_0"

    input:
    tuple val(meta), path(foreground_fasta), path(background_pool)

    output:
    tuple val(meta), path('biasaway_background.fa'), emit: background
    path 'versions.yml', emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def sequence_length = params.background_sequence_length as int
    def nfold = params.biasaway_nfold as int
    def random_seed = params.biasaway_random_seed as int
    """
    if [ -d "${background_pool}" ]; then
        bg_root="${background_pool}"
    else
        mkdir -p extracted_background_pool
        gzip -dc ${background_pool} | tar xf - -C extracted_background_pool
        bg_root="extracted_background_pool"
    fi

    bg_dir="\${bg_root}/${sequence_length}bp"
    if [ ! -d "\$bg_dir" ]; then
        echo "ERROR: background directory '\$bg_dir' is missing from ${background_pool}" >&2
        exit 1
    fi

    biasaway g \\
        --foreground ${foreground_fasta} \\
        --bgdirectory "\$bg_dir" \\
        --nfold ${nfold} \\
        --seed ${random_seed} \\
        > biasaway_background.fa

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        biasaway: \$(biasaway -v 2>&1 | head -n 1)
    END_VERSIONS
    """

    stub:
    """
    touch biasaway_background.fa
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        biasaway: stub
    END_VERSIONS
    """
}
