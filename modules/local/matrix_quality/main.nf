//
// Evaluate motif quality against peaks and BiasAway background sequences (RSAT
// matrix-quality). One process execution produces one self-contained report
// directory per motif and analysis variant (untrimmed or trimmed).
//

process MATRIX_QUALITY {
    tag "${meta.motif_id ?: meta.id} (${meta.analysis ?: 'untrimmed'})"
    label 'process_long'

    container "docker://biocontainers/rsat:20240507_cv1"

    input:
    tuple val(meta), path(motif), path(peaks_fasta), path(biasaway_fasta), path(background)

    output:
    // One directory per motif and analysis variant with the full HTML report
    // and its figures/tables.
    tuple val(meta), path('*_matrix_quality'), emit: report

    when:
    task.ext.when == null || task.ext.when

    script:
    def sample_id = meta.sample_id ?: meta.id
    def motif_id = meta.motif_id ?: meta.id
    def analysis = meta.analysis ?: 'untrimmed'
    def report_id = "${sample_id}__${motif_id}_${analysis}"
    def prefix = task.ext.prefix ?: "mq_out_${report_id}"
    def kfold = 5
    """
    export HOME=\$PWD

    # k-fold cross-validation requires at least k non-redundant matrix sites.
    # A trimmed matrix can collapse to a single repeated core sequence, so fall
    # back to matrix-sites only (no CV) in that case.
    unique_sites=\$(awk -F';' '/^BS/{seq=\$1; sub(/^BS[[:space:]]+/,"",seq); gsub(/[[:space:]]/,"",seq); print seq}' $motif | sort -u | wc -l)
    if [ "\$unique_sites" -lt ${kfold} ]; then
        cv_options="-no_cv"
    else
        cv_options="-kfold ${kfold}"
    fi

    matrix-quality \\
        -v 1 \\
        -ms $motif \\
        -matrix_format transfac \\
        \$cv_options \\
        -seq peaks $peaks_fasta \\
        -seq background $biasaway_fasta \\
        -seq_format fasta \\
        -perm peaks 10 \\
        -perm background 10 \\
        -bgfile $background \\
        -bg_format oligo-analysis \\
        -plot peaks occ_proba \\
        -plot peaks nwd \\
        -plot background occ_proba \\
        -plot background nwd \\
        -o ${prefix}/mq_out

    matrix_subdir=\$(find ${prefix} -mindepth 1 -maxdepth 1 -type d ! -name '.*' | head -n 1)
    mv "\$matrix_subdir" ${report_id}_matrix_quality
    mv ${report_id}_matrix_quality/mq_out_synthesis.html ${report_id}_matrix_quality/${report_id}_synthesis.html
    """

    stub:
    def sample_id = meta.sample_id ?: meta.id
    def motif_id = meta.motif_id ?: meta.id
    def analysis = meta.analysis ?: 'untrimmed'
    def report_id = "${sample_id}__${motif_id}_${analysis}"
    """
    mkdir -p ${report_id}_matrix_quality
    touch ${report_id}_matrix_quality/${report_id}_synthesis.html
    """
}
