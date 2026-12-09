//
// Evaluate motif quality against peaks and upstream regions (RSAT matrix-quality)
// One process execution produces one self-contained report directory per motif
// and analysis variant (untrimmed or trimmed).
//

process MATRIX_QUALITY {
    tag "${meta.motif_id ?: meta.id} (${meta.analysis ?: 'untrimmed'})"
    label 'process_long'

    container "docker://biocontainers/rsat:20240507_cv1"

    input:
    tuple val(meta), path(motif), path(peaks_fasta), path(upstream_fasta), path(background)

    output:
    // One directory per motif and analysis variant with the full HTML report
    // and its figures/tables.
    tuple val(meta), path('*_matrix_quality'), emit: report

    when:
    task.ext.when == null || task.ext.when

    script:
    def motif_id = meta.motif_id ?: meta.id
    def analysis = meta.analysis ?: 'untrimmed'
    def report_id = "${motif_id}_${analysis}"
    def prefix = task.ext.prefix ?: "mq_out_${report_id}"
    """
    export HOME=\$PWD

    matrix-quality \\
        -v 1 \\
        -ms $motif \\
        -matrix_format transfac \\
        -kfold 5 \\
        -seq peaks $peaks_fasta \\
        -seq upstream $upstream_fasta \\
        -seq_format fasta \\
        -perm peaks 10 \\
        -perm upstream 10 \\
        -bgfile $background \\
        -bg_format oligo-analysis \\
        -plot peaks occ_proba \\
        -plot peaks nwd \\
        -plot upstream occ_proba \\
        -plot upstream nwd \\
        -o ${prefix}/mq_out

    matrix_subdir=\$(find ${prefix} -mindepth 1 -maxdepth 1 -type d ! -name '.*' | head -n 1)
    mv "\$matrix_subdir" ${report_id}_matrix_quality
    mv ${report_id}_matrix_quality/mq_out_synthesis.html ${report_id}_matrix_quality/${report_id}_synthesis.html
    """

    stub:
    def motif_id = meta.motif_id ?: meta.id
    def analysis = meta.analysis ?: 'untrimmed'
    def report_id = "${motif_id}_${analysis}"
    """
    mkdir -p ${report_id}_matrix_quality
    touch ${report_id}_matrix_quality/${report_id}_synthesis.html
    """
}
