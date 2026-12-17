//
// Summarize matrix-quality metrics for one dataset: export the metrics table
// and the combined heatmap/logo/overfitting plot under
// results/matrix_quality_summary/<dataset>/<trimmed|untrimmed>/.
//

process MATRIX_QUALITY_METRICS {
    tag "${dataset_id}"
    label 'process_single'

    input:
    tuple val(dataset_id), path(matrix_quality_reports, stageAs: 'reports/*'), path(jaspar_files, stageAs: 'motifs_and_logos/*'), path(top_motif_ft_files, stageAs: 'top_motifs/*')
    path curation_table, stageAs: 'curation_motifs.csv'

    output:
    path "${dataset_id}", emit: results

    script:
    def curation_arg = curation_table ? curation_table.toString() : ''
    """
    mkdir -p matrix_quality

    for report_dir in reports/*; do
        report_name=\$(basename "\$report_dir")
        report_id=\${report_name%_matrix_quality}
        dataset_part=\${report_id%%__*}
        rest=\${report_id#*__}
        analysis=\${rest##*_}
        motif_id=\${rest%_*}
        mkdir -p "matrix_quality/\${dataset_part}/\${motif_id}/\${analysis}"
        cp -r "\$report_dir"/. "matrix_quality/\${dataset_part}/\${motif_id}/\${analysis}/"
    done

    mkdir -p "${dataset_id}"

    matrix_quality_metrics.R \
        "${dataset_id}" \
        matrix_quality \
        motifs_and_logos \
        top_motifs \
        "${curation_arg}" \
        "${dataset_id}" \
        "${params.outdir}/motifs_and_logos"
    """
}
