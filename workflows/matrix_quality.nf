/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Matrix quality evaluation workflow
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

STEPS
   Genome annotation download (NCBI datasets)
   TSS window preparation (awk)
   Genome sequence extraction (bedtools getfasta)
   Background model (RSAT create-background-model)
   Motif splitting (one TRANSFAC record per task)
   Motif trimming (reference motif_trimming module)
   Matrix quality evaluation (RSAT matrix-quality, trimmed and untrimmed per motif)
*/

include { GET_ANNOTATIONS } from '../modules/local/get_annotations/main.nf'
include { TSS_WINDOWS } from '../modules/local/tss_windows/main.nf'
include { BEDTOOLS_GETFASTA as GETFASTA_UPSTREAM } from '../modules/local/bedtools/getfasta/main.nf'
include { BEDTOOLS_GETFASTA as GETFASTA_PEAKS } from '../modules/local/bedtools/getfasta/main.nf'
include { BACKGROUND_MODEL } from '../modules/local/background_model/main.nf'
include { SPLIT_MOTIFS } from '../modules/local/split_motifs/main.nf'
include { MOTIF_TRIMMING } from '../modules/local/motif_trimming/external/main.nf'
include { MATRIX_QUALITY } from '../modules/local/matrix_quality/main.nf'

workflow MATRIX_QUALITY_EVAL {
    main:
    // Genome/peak/motif inputs and the shared assembly metadata.
    genome_fasta = file(params.genome_fasta)
    peaks_narrowpeak = file(params.peaks_narrowpeak)
    motifs_transfac = file(params.motifs_transfac)

    // Assembly ID (e.g. TAIR10) links annotation, sequences and background model.
    assembly_name = genome_fasta.baseName.tokenize('.').first()
    meta = [id: assembly_name, species: params.species_name]

    ch_genome = channel.value([meta, genome_fasta])
    ch_peaks = channel.value([meta, peaks_narrowpeak])
    ch_motifs = channel.value([meta, motifs_transfac])

    // Download the NCBI annotation for the species/assembly.
    GET_ANNOTATIONS(ch_genome)
    ch_gff = GET_ANNOTATIONS.out.gff

    // Harmonize contig names and build TSS windows (-1000/+200) from the GFF.
    tss_input = ch_gff
        .map { m, gff -> [m.id, m, gff] }
        .join(ch_genome.map { m, genome -> [m.id, genome] })
        .map { id, m, gff, genome -> [m, gff, genome] }
    TSS_WINDOWS(tss_input)
    ch_tss_bed = TSS_WINDOWS.out.tss_bed

    // Extract upstream TSS window sequences.
    getfasta_upstream_input = ch_tss_bed
        .map { m, bed -> [m.id, m, bed] }
        .join(ch_genome.map { m, genome -> [m.id, genome] })
        .map { id, m, bed, genome -> [m, bed, genome] }
    GETFASTA_UPSTREAM(getfasta_upstream_input)
    ch_upstream_fa = GETFASTA_UPSTREAM.out.fasta

    // Extract peak sequences.
    getfasta_peaks_input = ch_peaks
        .map { m, peaks -> [m.id, m, peaks] }
        .join(ch_genome.map { m, genome -> [m.id, genome] })
        .map { id, m, peaks, genome -> [m, peaks, genome] }
    GETFASTA_PEAKS(getfasta_peaks_input)
    ch_peaks_fa = GETFASTA_PEAKS.out.fasta

    // Build a first-order Markov background model from the genome.
    BACKGROUND_MODEL(ch_genome)
    ch_background = BACKGROUND_MODEL.out.background

    // Split the TRANSFAC collection so that every motif is processed on its own.
    SPLIT_MOTIFS(ch_motifs)
    ch_motif_records = SPLIT_MOTIFS.out.motif_files
        .flatMap { m, motif_files ->
            def records = motif_files instanceof List ? motif_files : [motif_files]
            records.collect { motif_file ->
                [m + [motif_id: motif_file.baseName], motif_file]
            }
        }

    // Trim low-information edges of each motif (reference motif_trimming module).
    ch_trim_input = ch_motif_records.map { m, motif_file -> [m, motif_file, 'tf', 'tf'] }
    MOTIF_TRIMMING(ch_trim_input)
    ch_trimmed = MOTIF_TRIMMING.out.trimmed_motif

    // matrix-quality is evaluated twice per motif:
    //   untrimmed - the original TRANSFAC record keeps its BS site lines, which
    //               enables 5-fold cross-validation and populated matrix-site
    //               distributions (matches the legacy evaluate_matrix.sh output).
    //   trimmed   - the matrix produced by the reference motif_trimming module.
    ch_untrimmed_records = ch_motif_records.map { m, motif_file ->
        [m + [analysis: 'untrimmed'], motif_file]
    }
    ch_trimmed_records = ch_trimmed.map { m, trimmed, trim_values ->
        [m + [analysis: 'trimmed'], trimmed]
    }

    // The peak, upstream and background channels each contain a single
    // assembly-level value, so they are combined with every matrix record
    // (a key-based `join` would collapse records that share the assembly ID).
    matrix_quality_input = ch_untrimmed_records
        .mix(ch_trimmed_records)
        .combine(ch_peaks_fa.map { m, fasta -> fasta })
        .combine(ch_upstream_fa.map { m, fasta -> fasta })
        .combine(ch_background.map { m, background -> background })
        .map { m, motif_file, peaks_fa, upstream_fa, background ->
            [m, motif_file, peaks_fa, upstream_fa, background]
        }
    MATRIX_QUALITY(matrix_quality_input)
}
