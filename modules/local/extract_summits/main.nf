
process EXTRACT_SUMMITS {
   tag "$meta.id"
   // label "process_medium"

   input:
   tuple val(meta), path(peak), path(fasta), path(chrom_size)

   output:
   tuple val(meta), path('peak_summit.bed'), path(fasta), path(chrom_size)

   shell:
   """
   awk '{print \$1"\\t"(\$2+\$10)"\\t"(\$2+\$10+1)}' !{peak} > peak_summit.bed
   """
}

