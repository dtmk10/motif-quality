//
// Build harmonized GFF and TSS windows (-1000/+200) from genome annotations
//

process TSS_WINDOWS {
    tag "$meta.id"
    label 'process_single'

    container "docker://cbgr/jaspar_curation_base:0.9.1"

    input:
    tuple val(meta), path(gff), path(genome)

    output:
    tuple val(meta), path("*.harmonized.gff"), emit: harmonized_gff
    tuple val(meta), path("*.tss_windows.bed"), emit: tss_bed
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    shell:
    """
    cat !{genome} | grep "^>" | sed "s/>//g" | cut -f1 -d " " | sort | uniq > fasta_chr.txt

    cat !{gff} | awk '/^##sequence-region/ {print \$2}' | cut -f2 -d" " > gff_chr.txt

    awk 'BEGIN{FS=OFS="\\t"}
    NR == FNR {gff_id[FNR] = \$1;next}
    FNR == 1 && NR > FNR {file_idx++}
    file_idx == 1 {ref_map[gff_id[FNR]] = \$1; next}
    file_idx == 2 {
          if (/^#/) next
          if (\$1 in ref_map) {
              \$1 = ref_map[\$1]
              print
          }
    }' gff_chr.txt fasta_chr.txt !{gff} > !{meta.id}.harmonized.gff

    awk -F'\\t' '\$3 == "gene" {
        if (match(\$9, /locus_tag=([^;]+)/, arr)) gene_id = arr[1];
        else if (match(\$9, /ID=([^;]+)/, arr)) gene_id = arr[1];
        else gene_id = "gene_" NR;

        if (\$7 == "+") {
            tss = \$4 - 1;
            start = tss - 1000;
            end = tss + 200;
        } else if (\$7 == "-") {
            tss = \$5;
            start = tss - 200;
            end = tss + 1000;
        }
        if (start < 0) start = 0;
        print \$1 "\\t" start "\\t" end "\\t" gene_id "\\t0\\t" \$7;
    }' !{meta.id}.harmonized.gff > !{meta.id}.tss_windows.bed

    cat <<-END_VERSIONS > versions.yml
    "!{task.process}":
        awk: \$(awk --version 2>/dev/null | head -n 1 || echo "unknown")
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.harmonized.gff ${meta.id}.tss_windows.bed
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        awk: stub
    END_VERSIONS
    """
}
