# convert-matrix \
#         -i $discovered_motif \
#         --from ${input_format} --to ${out_format} \
#         --trim TRUE \
#         --IC_threshold ${params.trim_threshold} \
#         --spike_IC_threshold ${params.trim_spike_threshold} \
#         --trim_values_output trim_values.tsv \
#         --output_file trimmed_motif.${out_format}

convert-matrix \
        -i test/discovered_motifs/dyads_m1/bZIP59-I1_dyads_m1.tf \
        -from transfac -to transfac \
        -trim TRUE \
        -IC_threshold 0.3 \
        -spike_IC_threshold 0.6 \
        -trim_values_output trim_values.tsv \
        -output_file trimmed_motif.meme
