SPECIES=$1
ASSEMBLY=$2
PEAKS=$3
MOTIF=$4

if ! command -v datasets &> /dev/null; then
    echo "Downloading NCBI datasets CLI..."
    curl -sL 'https://ftp.ncbi.nlm.nih.gov/pub/datasets/command-line/v2/linux-amd64/datasets' -o datasets
    chmod +x datasets
    DATASETS_BIN="./datasets"
else
    DATASETS_BIN="datasets"
fi

ASSEMBLY_NAME=$(echo $ASSEMBLY | sed "s/\..*//g")

bash get_annotations.sh $SPECIES $ASSEMBLY_NAME

bash get_all_upstream.sh $ASSEMBLY_NAME

bash get_fasta.sh $ASSEMBLY test/$ASSEMBLY_NAME.tss_windows.bed test/upstream.fa

bash background_model.sh $ASSEMBLY

bash get_fasta.sh $ASSEMBLY $PEAKS test/peaks.fa

bash matrix-quality.sh $MOTIF test/peaks.fa test/upstream.fa test/dataset.ms
