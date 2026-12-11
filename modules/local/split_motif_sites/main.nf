//
// Split the RSAT per-algorithm site files (`.ft`) and the trim-values table into
// one `.ft` + one trim-values file per motif. This mirrors the site-splitting
// part of the reference `select_top_k.py` (which normally also performs motif
// selection); here every discovered motif is evaluated, so only the split is
// retained. The resulting pairs feed the reference EXTRACT_SITES module.
//

process SPLIT_MOTIF_SITES {
    tag "$meta.id"
    label 'process_single'

    container "docker://cbgr/jaspar_curation_base:0.9.1"

    input:
    tuple val(meta), path(sites_files), path(trim_values), path(genome)

    output:
    tuple val(meta), path('per_motif/*.ft'), path('per_motif/*_trim_values.txt'), path(genome), emit: per_motif
    path 'versions.yml', emit: versions

    script:
    def site_files_arg = sites_files instanceof List ? sites_files.join(' ') : sites_files
    """
    mkdir -p per_motif

    # Header expected by extract_motif_sites.R (site/strand/start/end).
    printf 'site\\tft_type\\tmotif_name\\tstrand\\tstart\\tend\\tsequence\\tweight\\n' > per_motif/_header.tmp

    # One record per motif that survived trimming (first column of trim_values).
    tail -n +2 ${trim_values} | cut -f1 | while IFS= read -r motif_id; do
        sites_out="per_motif/\${motif_id}.ft"
        cp per_motif/_header.tmp "\${sites_out}"
        for site_file in ${site_files_arg}; do
            awk -F '\\t' -v motif="\${motif_id}" '\$2 == "site" && index(\$3, motif) > 0' "\${site_file}" >> "\${sites_out}"
        done
        # Keep only motifs that actually have reported sites.
        if [ "\$(wc -l < "\${sites_out}")" -gt 1 ]; then
            awk -F '\\t' -v motif="\${motif_id}" 'NR == 1 || \$1 == motif' ${trim_values} \
                > "per_motif/\${motif_id}_trim_values.txt"
        else
            rm -f "\${sites_out}"
        fi
    done
    rm -f per_motif/_header.tmp

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        awk: \$(awk --version 2>/dev/null | head -n 1 || echo "unknown")
    END_VERSIONS
    """
}
