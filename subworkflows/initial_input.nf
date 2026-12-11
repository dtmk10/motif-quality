// 
// Create channel from mapping file
// 

workflow INITIAL_INPUT_PEAKS {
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
    def peak = file(row.Peaks)

    return peak
}