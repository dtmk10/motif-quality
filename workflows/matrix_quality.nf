/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Matrix quality evaluation workflow
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The workflow is driven by a samplesheet. Each row describes one sample:
    sample_id, genome_fasta, peaks_narrowpeak, foreground_fasta,
    motifs_transfac, background_pool

A sample supplies either a narrowPeak file plus genome (foreground sequences are
extracted with bedtools) or a ready-made foreground FASTA (used as-is).

STEPS
   Genome sequence extraction for NarrowPeaks (bedtools getfasta), when needed
   BiasAway GC-matched background from a precomputed 100 bp pool
   Combined foreground + BiasAway background FASTA
   RSAT background model (create-background-model)
   Motif splitting (one TRANSFAC record per task)
   Motif trimming (reference motif_trimming module)
   Matrix quality evaluation (RSAT matrix-quality, trimmed and untrimmed per motif)
*/

include { BEDTOOLS_GETFASTA as GETFASTA_PEAKS } from '../modules/local/bedtools/getfasta/main.nf'
include { BIASAWAY } from '../modules/local/biasaway/main.nf'
include { COMBINE_BACKGROUND } from '../modules/local/combine_background/main.nf'
include { BACKGROUND_MODEL } from '../modules/local/background_model/main.nf'
include { SPLIT_MOTIFS } from '../modules/local/split_motifs/main.nf'
include { MOTIF_TRIMMING } from '../modules/local/motif_trimming/external/main.nf'
include { MATRIX_QUALITY } from '../modules/local/matrix_quality/main.nf'

workflow MATRIX_QUALITY_EVAL {
    main:
    // One row per sample. Paths are resolved relative to the launch directory.
    ch_samples = channel.fromPath(params.samplesheet)
        .splitCsv(header: true)
        .map { row ->
            def sample_id = row.sample_id.trim()
            def meta = [id: sample_id, sample_id: sample_id]
            def genome = row.genome_fasta?.trim() ? file(row.genome_fasta, checkIfExists: true) : null
            def peaks = row.peaks_narrowpeak?.trim() ? file(row.peaks_narrowpeak, checkIfExists: true) : null
            def foreground = row.foreground_fasta?.trim() ? file(row.foreground_fasta, checkIfExists: true) : null
            def motifs = file(row.motifs_transfac, checkIfExists: true)
            def pool = file(row.background_pool, checkIfExists: true)
            [meta, genome, peaks, foreground, motifs, pool]
        }

    // Foreground comes either from a ready-made FASTA or from bedtools extraction.
    ch_foreground_from_fasta = ch_samples
        .filter { meta, genome, peaks, foreground, motifs, pool -> foreground != null }
        .map { meta, genome, peaks, foreground, motifs, pool -> [meta, foreground] }

    ch_foreground_from_peaks = ch_samples
        .filter { meta, genome, peaks, foreground, motifs, pool -> foreground == null }
        .map { meta, genome, peaks, foreground, motifs, pool -> [meta, peaks, genome] }
    GETFASTA_PEAKS(ch_foreground_from_peaks)
    ch_peaks_fa = GETFASTA_PEAKS.out.fasta.mix(ch_foreground_from_fasta)

    // Choose background sequences from the precomputed pool, matching the
    // mononucleotide (GC) distribution of the foreground.
    biasaway_input = ch_peaks_fa
        .map { meta, fasta -> [meta.id, meta, fasta] }
        .join(ch_samples.map { meta, genome, peaks, foreground, motifs, pool -> [meta.id, pool] })
        .map { id, meta, fasta, pool -> [meta, fasta, pool] }
    BIASAWAY(biasaway_input)
    ch_biasaway_fa = BIASAWAY.out.background

    // The RSAT background model is built from foreground + BiasAway background.
    combine_background_input = ch_peaks_fa
        .map { meta, fasta -> [meta.id, meta, fasta] }
        .join(ch_biasaway_fa.map { meta, fasta -> [meta.id, fasta] })
        .map { id, meta, peaks_fa, biasaway_fa -> [meta, peaks_fa, biasaway_fa] }
    COMBINE_BACKGROUND(combine_background_input)
    BACKGROUND_MODEL(COMBINE_BACKGROUND.out.fasta)
    ch_background = BACKGROUND_MODEL.out.background

    // Split every sample's TRANSFAC collection so that each motif is processed
    // on its own.
    ch_motifs = ch_samples.map { meta, genome, peaks, foreground, motifs, pool -> [meta, motifs] }
    SPLIT_MOTIFS(ch_motifs)
    ch_motif_records = SPLIT_MOTIFS.out.motif_files
        .flatMap { meta, motif_files ->
            def records = motif_files instanceof List ? motif_files : [motif_files]
            records.collect { motif_file ->
                [meta + [motif_id: motif_file.baseName], motif_file]
            }
        }

    // Trim low-information edges of each motif (reference motif_trimming module).
    ch_trim_input = ch_motif_records.map { meta, motif_file -> [meta, motif_file, 'tf', 'tf'] }
    MOTIF_TRIMMING(ch_trim_input)
    ch_trimmed = MOTIF_TRIMMING.out.trimmed_motif

    // matrix-quality is evaluated twice per motif:
    //   untrimmed - the original TRANSFAC record keeps its BS site lines, which
    //               enables 5-fold cross-validation and populated matrix-site
    //               distributions (matches the legacy evaluate_matrix.sh output).
    //   trimmed   - the matrix produced by the reference motif_trimming module.
    ch_untrimmed_records = ch_motif_records.map { meta, motif_file ->
        [meta + [analysis: 'untrimmed'], motif_file]
    }
    ch_trimmed_records = ch_trimmed.map { meta, trimmed, trim_values ->
        [meta + [analysis: 'trimmed'], trimmed]
    }

    // Collect the single foreground, BiasAway and background-model value of
    // every sample (one item per sample ID).
    ch_resources = ch_peaks_fa.map { meta, fasta -> [meta.id, fasta] }
        .join(ch_biasaway_fa.map { meta, fasta -> [meta.id, fasta] })
        .join(ch_background.map { meta, background -> [meta.id, background] })

    // Attach each motif record to the resources of its own sample. A plain
    // `combine` is used because motif IDs repeat across samples; the following
    // filter keeps only the matching sample, avoiding cross-product leakage.
    matrix_quality_input = ch_untrimmed_records
        .mix(ch_trimmed_records)
        .map { meta, motif_file -> [meta.id, meta, motif_file] }
        .combine(ch_resources)
        .filter { motif_sample_id, meta, motif_file, resource_sample_id, peaks_fa, biasaway_fa, background ->
            motif_sample_id == resource_sample_id
        }
        .map { motif_sample_id, meta, motif_file, resource_sample_id, peaks_fa, biasaway_fa, background ->
            [meta, motif_file, peaks_fa, biasaway_fa, background]
        }
    MATRIX_QUALITY(matrix_quality_input)
}
