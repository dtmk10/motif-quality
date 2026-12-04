fasta=$1

create-background-model -i $fasta -o test/dataset.ms -markov 1 -out_format oligo-analysis