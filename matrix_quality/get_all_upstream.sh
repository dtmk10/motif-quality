ASSEMBLY_NAME=$1
ASSEMBLY=$2

cat $ASSEMBLY | grep "^>" | sed "s/>//g" | cut -f1 -d " " | sort | uniq > test/fasta_chr.txt

cat test/$ASSEMBLY_NAME.gff | awk '/^##sequence-region/ {print $2}' | cut -f2 -d" " > test/gff_chr.txt

awk 'BEGIN{FS=OFS="\t"}
NR == FNR {gff_id[FNR] = $1;next}
FNR == 1 && NR > FNR {file_idx++}
file_idx == 1 {ref_map[gff_id[FNR]] = $1; next}
file_idx == 2 {
      if (/^#/) next
      if ($1 in ref_map) {
          $1 = ref_map[$1]
          print
      }
}' test/gff_chr.txt test/fasta_chr.txt test/$ASSEMBLY_NAME.gff > test/$ASSEMBLY_NAME.harmonized.gff

awk -F'\t' '$3 == "gene" {
    # Extract locus_tag (e.g. AT1G01010) or ID from column 9
    if (match($9, /locus_tag=([^;]+)/, arr)) gene_id = arr[1];
    else if (match($9, /ID=([^;]+)/, arr)) gene_id = arr[1];
    else gene_id = "gene_" NR;

    if ($7 == "+") {
        tss = $4 - 1;          # Convert 1-based GFF start to 0-based BED
        start = tss - 1000;
        end = tss + 200;
    } else if ($7 == "-") {
        tss = $5;              # Minus-strand TSS is at the 3'\'' end coordinate
        start = tss - 200;
        end = tss + 1000;
    }
    if (start < 0) start = 0;
    print $1 "\t" start "\t" end "\t" gene_id "\t0\t" $7;
}' test/$ASSEMBLY_NAME.harmonized.gff > test/$ASSEMBLY_NAME.tss_windows.bed
