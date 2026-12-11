//
// Persist the discovery inputs/outputs for one dataset in a `prepared/` folder
// that mirrors data_19_BANP/prepared:
//   <dataset_id>/<dataset_id>_test.fasta            (small-window peak FASTA)
//   <dataset_id>/<dataset_id>_motifs_discovered.tf   (merged RSAT TRANSFAC)
//

process PREPARE_DISCOVERY_OUTPUT {
    tag "$meta.id"
    label 'process_single'

    publishDir "${params.outdir}/prepared", mode: params.publish_dir_mode

    input:
    tuple val(meta), path(fasta), path(rsat_folder)

    output:
    tuple val(meta), path("${meta.id}/${meta.id}_test.fasta"), path("${meta.id}/${meta.id}_motifs_discovered.tf"), emit: prepared

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    mkdir -p ${meta.id}
    cp ${fasta} ${meta.id}/${meta.id}_test.fasta
    cp ${rsat_folder}/results/discovered_motifs/${meta.id}_motifs_discovered.tf ${meta.id}/${meta.id}_motifs_discovered.tf
    """
}
