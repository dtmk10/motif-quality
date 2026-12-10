// 
// Trimming of the motifs
//
// `convert-matrix` removes the TRANSFAC site (BS) lines when it trims a matrix.
// Without those sites RSAT matrix-quality cannot compute the matrix-sites and
// k-fold cross-validation distributions. The sites are therefore re-attached
// after trimming, keeping the residues aligned to the retained matrix columns.
// The output matrix is named `<motif>_trimmed` so plots carry the original name.
//

process MOTIF_TRIMMING {
    tag "${meta.motif_id ?: meta.id}"
    label "process_long"

    input:
    tuple val(meta), path(discovered_motif), val(input_format), val(out_format)

    output:
    tuple val(meta), path('*_trimmed.*'), path('trim_values.tsv')   , emit: trimmed_motif

    script:
    def motif_name = discovered_motif.baseName
    def trimmed_name = "${motif_name}_trimmed"
    """
    convert-matrix \
        -i $discovered_motif \
        --from ${input_format} --to ${out_format} \
        --trim TRUE \
        --IC_threshold ${params.motif_trim_threshold} \
        --spike_IC_threshold ${params.motif_trim_spike_threshold} \
        --trim_values_output trim_values.tsv \
        --output_file ${trimmed_name}.${out_format}

    if [ "${out_format}" = "tf" ]; then
        trim_left=\$(awk -F'\\t' 'NR==1{for(i=1;i<=NF;i++) if(\$i=="trim_left") c=i} NR==2{print \$c}' trim_values.tsv)
        trim_right=\$(awk -F'\\t' 'NR==1{for(i=1;i<=NF;i++) if(\$i=="trim_right") c=i} NR==2{print \$c}' trim_values.tsv)
        motif_size=\$(awk -F'\\t' 'NR==1{for(i=1;i<=NF;i++) if(\$i=="motif_size") c=i} NR==2{print \$c}' trim_values.tsv)
        trimmed_size=\$(( motif_size - trim_left - trim_right ))

        awk -F';' -v L="\$trim_left" -v W="\$trimmed_size" '
            /^BS/ {
                seq = \$1
                sub(/^BS[[:space:]]+/, "", seq)
                gsub(/[[:space:]]/, "", seq)
                start = \$3 + 0
                site = substr(seq, start + L, W)
                printf "BS  %s;%s; 1; %d;%s;%s\\n", site, \$2, W, \$5, \$6
            }
        ' ${discovered_motif} > ${trimmed_name}_sites.tmp

        nsites=\$(grep -c '^BS' ${trimmed_name}_sites.tmp || true)
        if [ "\$nsites" -gt 0 ]; then
            sed -i 's/^AC .*/AC  ${trimmed_name}/; s/^ID .*/ID  ${trimmed_name}/' ${trimmed_name}.${out_format}
            sed '\$d' ${trimmed_name}.${out_format} > ${trimmed_name}.body
            {
                cat ${trimmed_name}.body
                echo "BA  \$nsites sequences"
                echo "XX"
                cat ${trimmed_name}_sites.tmp
                echo "XX"
                echo "//"
            } > ${trimmed_name}.${out_format}.new
            mv ${trimmed_name}.${out_format}.new ${trimmed_name}.${out_format}
        fi
        rm -f ${trimmed_name}.body ${trimmed_name}_sites.tmp
    fi
    """

    stub:
    def motif_name = discovered_motif.baseName
    def trimmed_name = "${motif_name}_trimmed"
    """
    touch ${trimmed_name}.${out_format} trim_values.tsv
    """
}
