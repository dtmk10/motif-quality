//
// Split a TRANSFAC motif collection into one file per motif.
// Each record starts with an `AC` line and ends with `//`, so the motif ID
// from the `AC` line is used as the output file name.
//

process SPLIT_MOTIFS {
    tag "$meta.id"
    label 'process_single'

    container "docker://cbgr/jaspar_curation_base:0.9.1"

    input:
    tuple val(meta), path(motifs_transfac)

    output:
    tuple val(meta), path('motifs/*.tf'), emit: motif_files
    path 'versions.yml', emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def outdir = task.ext.prefix ?: 'motifs'
    """
    mkdir -p ${outdir}

    awk -v outdir="${outdir}" '
        \$1 == "AC" {
            motif_id = \$2
            outfile = outdir "/" motif_id ".tf"
            capture = 1
        }
        capture { print > outfile }
        substr(\$0, 1, 2) == "//" {
            if (capture) close(outfile)
            capture = 0
        }
    ' ${motifs_transfac}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        awk: \$(awk --version 2>/dev/null | head -n 1 || echo "unknown")
    END_VERSIONS
    """

    stub:
    def outdir = task.ext.prefix ?: 'motifs'
    """
    mkdir -p ${outdir}
    touch ${outdir}/stub_motif.tf

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        awk: stub
    END_VERSIONS
    """
}
