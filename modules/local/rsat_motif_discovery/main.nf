// 
// RSAT motif discovery
//

process RSAT_MOTIF_DISCOVERY {
    tag "$meta.id"
    label "process_long"
    publishDir "${params.outdir}/rsat", mode: 'copy', pattern: "*archive.zip"

    input:
    tuple val(meta), path(extended_peak_short_fa), path(summits), path(genome), path(chrom_size)

    output:
    tuple val(meta), path('*_peak-motifs'), path(summits), path(genome), path(chrom_size), emit: folder
    path "*archive.zip", emit: archive

    shell:
    """
    peak-motifs \
        -v 2 \
        -r_plot \
        -title !{meta.id} \
        -i !{extended_peak_short_fa} \
        -markov auto \
        -disco !{params.peakmotifs_disco} \
        -nmotifs !{params.peakmotifs_disco_nb_motifs} \
        -minol !{params.peakmotifs_disco_min_oligo} \
        -maxol !{params.peakmotifs_disco_max_oligo} \
        -no_merge_lengths \
        -ci !{params.peakmotifs_class_interval} \
        -noov \
        -2str \
        -origin center \
        -scan_markov 1 \
        -task !{params.peakmotifs_tasks} \
        -prefix !{meta.id} \
        -img_format png \
        -outdir !{meta.id}_peak-motifs ;

    rm -r !{meta.id}_peak-motifs/data ;
    rm -r !{meta.id}_peak-motifs/images_html ;
    rm -r !{meta.id}_peak-motifs/reports ;
    rm !{meta.id}_peak-motifs/*_synthesis.html ;
    rm -r !{meta.id}_peak-motifs/results/sites ;
    rm -r !{meta.id}_peak-motifs/results/composition ;
    rm -r !{meta.id}_peak-motifs/results/merged_words ;
    mv !{meta.id}_peak-motifs/*archive.zip .
    """
}