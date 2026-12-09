MOTIF=$1
OUTPUT=$2
# convert-matrix \
#         -i $discovered_motif \
#         --from ${input_format} --to ${out_format} \
#         --trim TRUE \
#         --IC_threshold ${params.trim_threshold} \
#         --spike_IC_threshold ${params.trim_spike_threshold} \
#         --trim_values_output trim_values.tsv \
#         --output_file trimmed_motif.${out_format}

convert-matrix \
        -i $MOTIF \
        -from tf -to tf \
        -trim_info 0.3 \
        -o test/trimmed_motif.tf

echo "Running matrix-scan"

matrix-scan -v 1 \
  -matrix_format transfac -m test/trimmed_motif.tf \
  -i test/peaks.fa -seq_format fasta \
  -bginput -markov 1 \
  -pseudo 1 -2str \
  -return sites,pval \
  -lth score 5 \
  -o test/hits.ft

echo "Converting"

convert-matrix \
        -from feature \
        -to transfac \
        -i test/hits.ft \
        -o $OUTPUT \
        -return counts,parameters,sites

rm test/trimmed_motif.tf