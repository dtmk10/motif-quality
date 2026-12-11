/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Motif discovery + matrix-quality workflow
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    This workflow forks the JASPAR curation pipeline from its reference
    implementation (data/CBGR-jaspar_curation_pipeline-75e5c33b8102) up to the
    motif-selection step. Motif selection (CENTRAL_ENRICHMENT + SELECT_TOPK) is
    replaced by the matrix-quality evaluation.

    Reference steps reused verbatim (containers preserved):
      INITIAL_INPUT_PEAKS -> SANITY_CHECKS -> INPUT_INT
      EXTRACT_SUMMITS -> SLOP_SMALL -> GETFASTA_SMALL
      RSAT_MOTIF_DISCOVERY -> MOTIF_TRIMMING_INTERNAL

    matrix-quality takeover:
      Foreground = the small-window peak FASTA used for discovery.
      Background = BiasAway GC-matched sequences from the sample's pool.
      One HTML report per discovered motif, for both the untrimmed and the
      reference-trimmed matrix.

    Input: a tab-separated mapping file with the reference columns plus a
    `Background_pool` column (see mapping.tsv).
--------------------------------------------------------------------------------------*/

include { INITIAL_INPUT_PEAKS } from '../subworkflows/initial_input.nf'
include { INPUT_INT } from '../subworkflows/input_int.nf'
include { SANITY_CHECKS } from '../modules/local/sanity_checks/main.nf'
include { EXTRACT_SUMMITS } from '../modules/local/extract_summits/main.nf'
include { BEDTOOLS_SLOP as SLOP_SMALL } from '../modules/local/bedtools/slop/main.nf'
include { BEDTOOLS_GETFASTA as GETFASTA_SMALL } from '../modules/local/bedtools/getfasta/main.nf'
include { RSAT_MOTIF_DISCOVERY } from '../modules/local/rsat_motif_discovery/main.nf'
include { MOTIF_TRIMMING_INTERNAL } from '../modules/local/motif_trimming/internal/main.nf'
include { PREPARE_DISCOVERY_OUTPUT } from '../modules/local/prepare_discovery_output/main.nf'

include { BIASAWAY } from '../modules/local/biasaway/main.nf'
include { COMBINE_BACKGROUND } from '../modules/local/combine_background/main.nf'
include { BACKGROUND_MODEL } from '../modules/local/background_model/main.nf'
include { SPLIT_MOTIFS as SPLIT_MOTIFS_UNTRIMMED } from '../modules/local/split_motifs/main.nf'
include { SPLIT_MOTIFS as SPLIT_MOTIFS_TRIMMED } from '../modules/local/split_motifs/main.nf'
include { MATRIX_QUALITY } from '../modules/local/matrix_quality/main.nf'

include { SPLIT_MOTIF_SITES } from '../modules/local/split_motif_sites/main.nf'
include { EXTRACT_SITES } from '../modules/local/extract_sites/main.nf'
include { GETFASTA_SITES } from '../modules/local/bedtools/getfasta_sites/main.nf'
include { EMBED_MOTIF_SITES } from '../modules/local/embed_motif_sites/main.nf'

workflow MOTIF_DISCOVERY_MATRIX_QUALITY {
    main:
    // ---------------------------------------------------------------------------------
    // Reference input: validate the mapping table and build the internal metadata
    // channel [meta, peak, genome_fasta, chrom_sizes].
    // ---------------------------------------------------------------------------------
    ch_mapping_table = channel.fromPath(params.mapping_file)

    initial_peaks = INITIAL_INPUT_PEAKS(ch_mapping_table).collect()
    SANITY_CHECKS(initial_peaks, ch_mapping_table)
    correct_internal = SANITY_CHECKS.out.correct_internal

    INPUT_INT(correct_internal)
    peaks_meta = INPUT_INT.out.inputs

    // ---------------------------------------------------------------------------------
    // Peak pre-processing and RSAT motif discovery (reference modules).
    // ---------------------------------------------------------------------------------
    summits_bed = EXTRACT_SUMMITS(peaks_meta)
    SLOP_SMALL(summits_bed, params.peak_window_small)
    small_slopped_bed = SLOP_SMALL.out.bed

    GETFASTA_SMALL(small_slopped_bed)
    small_peak_fasta = GETFASTA_SMALL.out.fasta

    RSAT_MOTIF_DISCOVERY(small_peak_fasta)

    // Rebuild the discovered-motif channel exactly as the reference
    // internal_processing subworkflow: the merged TRANSFAC (with BS site lines)
    // and the per-algorithm site files produced by RSAT.
    rsat_discovered_motifs = RSAT_MOTIF_DISCOVERY.out.folder
        .map { meta, path, summits, genome, chrom_sizes ->
            def transfac = file("$path/results/discovered_motifs/*.tf")
            def sites_files = file("$path/results/**.ft")
            [meta, transfac, sites_files, summits, genome, chrom_sizes]
        }

    // ---------------------------------------------------------------------------------
    // Reference motif trimming, verbatim. Only the TRANSFAC -> TRANSFAC conversion
    // is needed for matrix-quality (the MEME output is not consumed here).
    // ---------------------------------------------------------------------------------
    internal_format_channel = channel.of(['transfac', 'transfac'])
    motifs_options = rsat_discovered_motifs.combine(internal_format_channel)

    MOTIF_TRIMMING_INTERNAL(motifs_options)
    trimmed_motif = MOTIF_TRIMMING_INTERNAL.out.trimmed_motif

    // ---------------------------------------------------------------------------------
    // Split every motif collection into one TRANSFAC file per motif, keeping the
    // untrimmed discovered matrix (with sites) and the reference-trimmed matrix.
    // ---------------------------------------------------------------------------------
    ch_trimmed_split_input = trimmed_motif
        .map { meta, trimmed, trim_values, sites, summits, genome, chrom_sizes ->
            [meta + [analysis: 'trimmed'], trimmed]
        }
    SPLIT_MOTIFS_TRIMMED(ch_trimmed_split_input)
    ch_trimmed_records = SPLIT_MOTIFS_TRIMMED.out.motif_files
        .flatMap { meta, motif_files ->
            def records = motif_files instanceof List ? motif_files : [motif_files]
            records.collect { motif_file ->
                [meta + [motif_id: motif_file.baseName], motif_file]
            }
        }

    ch_untrimmed_split_input = rsat_discovered_motifs
        .map { meta, transfac, sites, summits, genome, chrom_sizes ->
            [meta + [analysis: 'untrimmed'], transfac]
        }
    SPLIT_MOTIFS_UNTRIMMED(ch_untrimmed_split_input)
    ch_untrimmed_records = SPLIT_MOTIFS_UNTRIMMED.out.motif_files
        .flatMap { meta, motif_files ->
            def records = motif_files instanceof List ? motif_files : [motif_files]
            records.collect { motif_file ->
                [meta + [motif_id: motif_file.baseName], motif_file]
            }
        }

    // ---------------------------------------------------------------------------------
    // Per-motif binding sites: split the RSAT .ft files and trim values into one
    // pair per motif, then reuse the reference EXTRACT_SITES -> GETFASTA_SITES
    // modules to publish .bed and .sites files under results/motif_sites/.
    // ---------------------------------------------------------------------------------
    ch_sites_split_input = trimmed_motif
        .map { meta, trimmed, trim_values, sites, summits, genome, chrom_sizes ->
            [meta, sites, trim_values, genome]
        }
    SPLIT_MOTIF_SITES(ch_sites_split_input)

    ch_per_motif_sites = SPLIT_MOTIF_SITES.out.per_motif
        .flatMap { meta, ft_files, trim_files, genome ->
            def fts = ft_files instanceof List ? ft_files : [ft_files]
            def trims = trim_files instanceof List ? trim_files : [trim_files]
            def trim_by_id = trims.collectEntries { trim_file ->
                def motif_id = trim_file.baseName.replaceFirst(/_trim_values$/, '')
                [motif_id, trim_file]
            }
            fts.collect { ft_file ->
                def motif_id = ft_file.baseName
                [meta + [motif_id: motif_id], ft_file, trim_by_id[motif_id], genome]
            }
        }
    EXTRACT_SITES(ch_per_motif_sites)
    GETFASTA_SITES(EXTRACT_SITES.out)
    ch_motif_sites_fasta = GETFASTA_SITES.out.fasta

    // ---------------------------------------------------------------------------------
    // Re-attach the trimmed site sequences to the trimmed per-motif matrices.
    // convert-matrix --trim drops the TRANSFAC BS lines, which disables matrix
    // cross-validation. The .sites FASTA produced above holds exactly the same
    // trimmed sequences, so embedding them restores the BS lines and lets
    // matrix-quality run k-fold cross-validation on the trimmed matrices too.
    // ---------------------------------------------------------------------------------
    ch_trimmed_with_sites = ch_trimmed_records
        .map { meta, motif_file -> [[meta.id, meta.motif_id], meta, motif_file] }
        .join(
            ch_motif_sites_fasta
                .map { meta, sites_fasta, genome -> [[meta.id, meta.motif_id], sites_fasta] },
            remainder: true
        )
        .map { key, meta, motif_file, sites_fasta -> [meta, motif_file, sites_fasta] }
        .branch { meta, motif_file, sites_fasta ->
            with_sites: sites_fasta != null
            without_sites: sites_fasta == null
        }

    EMBED_MOTIF_SITES(ch_trimmed_with_sites.with_sites)
    ch_trimmed_records_with_sites = EMBED_MOTIF_SITES.out.matrix
        .mix(ch_trimmed_with_sites.without_sites.map { meta, motif_file, sites_fasta -> [meta, motif_file] })

    // ---------------------------------------------------------------------------------
    // Foreground sequences and BiasAway background.
    // ---------------------------------------------------------------------------------
    ch_foreground = small_peak_fasta
        .map { meta, fasta, summits, genome, chrom_sizes -> [meta, fasta] }

    // Background pool per dataset, read from the extra mapping-file column.
    ch_background_pool = channel.fromPath(params.mapping_file)
        .splitCsv(sep: '\t', header: true)
        .map { row ->
            def dataset_id = "${row.Batch_name.trim()}-${row.Dataset_ID.trim()}"
            def pool = file(row.Background_pool.trim(), checkIfExists: true)
            [dataset_id, pool]
        }

    biasaway_input = ch_foreground
        .map { meta, fasta -> [meta.id, meta, fasta] }
        .join(ch_background_pool)
        .map { dataset_id, meta, fasta, pool -> [meta, fasta, pool] }
    BIASAWAY(biasaway_input)
    ch_biasaway_fa = BIASAWAY.out.background

    // RSAT background model is built from foreground + BiasAway background.
    combine_background_input = ch_foreground
        .map { meta, fasta -> [meta.id, meta, fasta] }
        .join(ch_biasaway_fa.map { meta, fasta -> [meta.id, fasta] })
        .map { dataset_id, meta, peaks_fa, biasaway_fa -> [meta, peaks_fa, biasaway_fa] }
    COMBINE_BACKGROUND(combine_background_input)
    BACKGROUND_MODEL(COMBINE_BACKGROUND.out.fasta)
    ch_background = BACKGROUND_MODEL.out.background

    // ---------------------------------------------------------------------------------
    // Persist a prepared/ folder that mirrors data_19_BANP/prepared:
    //   <dataset_id>/<dataset_id>_test.fasta
    //   <dataset_id>/<dataset_id>_motifs_discovered.tf
    // ---------------------------------------------------------------------------------
    prepare_discovery_input = RSAT_MOTIF_DISCOVERY.out.folder
        .map { meta, folder, summits, genome, chrom_sizes -> [meta.id, meta, folder] }
        .join(ch_foreground.map { meta, fasta -> [meta.id, fasta] })
        .map { dataset_id, meta, folder, fasta -> [meta, fasta, folder] }
    PREPARE_DISCOVERY_OUTPUT(prepare_discovery_input)

    // ---------------------------------------------------------------------------------
    // Attach the per-dataset resources to each motif and run matrix-quality.
    // ---------------------------------------------------------------------------------
    ch_resources = ch_foreground.map { meta, fasta -> [meta.id, fasta] }
        .join(ch_biasaway_fa.map { meta, fasta -> [meta.id, fasta] })
        .join(ch_background.map { meta, background -> [meta.id, background] })
        .map { dataset_id, peaks_fa, biasaway_fa, background -> [dataset_id, peaks_fa, biasaway_fa, background] }

    // NOTE: `join` keeps at most one match per key, which would collapse all
    // motifs of a dataset onto a single resource tuple. `combine` + filter
    // broadcasts the per-dataset resources to every motif instead.
    matrix_quality_input = ch_untrimmed_records
        .mix(ch_trimmed_records_with_sites)
        .combine(ch_resources)
        .filter { meta, motif_file, dataset_id, peaks_fa, biasaway_fa, background ->
            meta.id == dataset_id
        }
        .map { meta, motif_file, dataset_id, peaks_fa, biasaway_fa, background ->
            [meta, motif_file, peaks_fa, biasaway_fa, background]
        }
    MATRIX_QUALITY(matrix_quality_input)
}
