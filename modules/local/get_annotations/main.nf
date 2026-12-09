//
// Download genome annotations from NCBI datasets
//

process GET_ANNOTATIONS {
    tag "$meta.id"
    label 'process_single'

    container "docker://cbgr/jaspar_curation_base:0.9.1"

    input:
    tuple val(meta), path(assembly)

    output:
    tuple val(meta), path("*.gff"), emit: gff
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    shell:
    """
    if ! command -v datasets &> /dev/null; then
        echo "Downloading NCBI datasets CLI..."
        curl -sL 'https://ftp.ncbi.nlm.nih.gov/pub/datasets/command-line/v2/linux-amd64/datasets' -o datasets
        chmod +x datasets
        DATASETS_BIN="./datasets"
    else
        DATASETS_BIN="datasets"
    fi

    ACCESSION=\$(\$DATASETS_BIN summary genome taxon "!{meta.species}" --as-json-lines |
    grep "!{meta.id}" |
    grep -oE '"accession":"GCF_[0-9]+\\.[0-9]+"' |
    head -n 1 |
    cut -d '"' -f 4)

    \$DATASETS_BIN download genome accession \$ACCESSION --include gff3 --filename !{meta.id}.gff3
    python3 -m zipfile -e !{meta.id}.gff3 .
    mv ncbi_dataset/data/\$ACCESSION/genomic.gff !{meta.id}.gff

    cat <<-END_VERSIONS > versions.yml
    "!{task.process}":
        datasets: \$(datasets version 2>/dev/null | head -n 1 || echo "unknown")
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.gff
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        datasets: stub
    END_VERSIONS
    """
}
