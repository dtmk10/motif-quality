set -euo pipefail

SPECIES=$1
ASSEMBLY=$2
PEAKS=$3
MOTIF=$4

mkdir -p test

ASSEMBLY_NAME=$(echo $ASSEMBLY | sed "s/\..*//g" | rev | cut -f1 -d"/" | rev)

bash matrix_quality/get_annotations.sh "$SPECIES" $ASSEMBLY_NAME

bash matrix_quality/get_all_upstream.sh $ASSEMBLY_NAME $ASSEMBLY

bash matrix_quality/get_fasta.sh $ASSEMBLY test/$ASSEMBLY_NAME.tss_windows.bed test/upstream.fa

bash matrix_quality/background_model.sh $ASSEMBLY

bash matrix_quality/get_fasta.sh $ASSEMBLY $PEAKS test/peaks.fa

# bash matrix_quality/trimm_matrix.sh $MOTIF test/trimmed_embed_motif.tf

bash matrix_quality/matrix-quality.sh $MOTIF test/peaks.fa test/upstream.fa test/dataset.ms
