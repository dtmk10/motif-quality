SPECIES=$1
ASSEMBLY_NAME=$2

# if ! command -v datasets &> /dev/null; then
#     # echo "Downloading NCBI datasets CLI..."
#     # curl -sL 'https://ftp.ncbi.nlm.nih.gov/pub/datasets/command-line/v2/linux-amd64/datasets' -o datasets
#     # chmod +x datasets
#     # DATASETS_BIN="./datasets"
# else
#     DATASETS_BIN="datasets"
# fi

# ASSEMBLY_NAME=$(echo $ASSEMBLY | sed "s/\..*//g")

ACCESSION=$($DATASETS_BIN summary genome taxon $SPECIES --as-json-lines | 
grep "$ASSEMBLY_NAME" |
grep -oE '"accession":"GCF_[0-9]+\.[0-9]+"' |
head -n 1 |
cut -d '"' -f 4)

$DATASETS_BIN download genome accession $ACCESSION --include gff3 --filename test/$ASSEMBLY_NAME.gff3
unzip test/$ASSEMBLY_NAME.gff3
mv ncbi_dataset/data/$ACCESSION/genomic.gff test/$ASSEMBLY_NAME.gff

