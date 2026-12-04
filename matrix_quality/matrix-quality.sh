motif=$1
peaks_fasta=$2
upstream_fasta=$3
background=$4

matrix-quality \
    -v 1 \
    -ms $motif \
    -matrix_format transfac \
    -kfold 5 \
    -seq peaks $peaks_fasta \
    -seq upstream $upstream_fasta \
    -seq_format fasta \
    -perm peaks 10 \
    -perm upstream 10 \
    -bgfile $background \
    -bg_format oligo-analysis \
    -plot peaks occ_proba \
    -plot peaks nwd \
    -plot upstream occ_proba \
    -plot upstream nwd \
    -o test/matrix_quality_results/mq_out