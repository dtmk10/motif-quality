// 
// Create channel from mapping file
// 

workflow INPUT_INT {
    take:
    mapping_file

    main:
    inputs = mapping_file
        .splitCsv( header:true , sep:'\t')
        .map { create_mapping_channel(it) }

    emit:
    inputs
}

def create_mapping_channel(LinkedHashMap row) {
    def meta = [:]
    meta.id = row.Batch_name + "-" + row.Dataset_ID
    meta.genome_version = row.Genome_version
    meta.taxon = row.Taxon
    meta.tf = row.TF
    meta.taxon_id = row.Taxon_ID
    meta.data_type = row.Data
    meta.source = row.Source
    meta.batch = row.Batch_name

    def peak = file(row.Peaks)
    def genome_fa = file(row.Genome_fasta)
    def chrom_size = file(row.Chrom_sizes)

    return [meta, peak, genome_fa, chrom_size]
}