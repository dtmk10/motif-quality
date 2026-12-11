// 
// Sanity checks of the mapping table
// 

// takes in the mapping table, external and internal files
// outputs correct and incorrect tables

process SANITY_CHECKS {
    tag "$mapping_table"
    // label "process_low"

    input:
    path(peaks)
    path(mapping_table)

    output:
    path("correct_internal.tsv"), emit: correct_internal
    path("wrong_internal.tsv"), emit: wrong_internal
    path("correct_external.tsv"), emit: correct_external
    path("wrong_external.tsv"), emit: wrong_external
    path("format_warnings.log"), emit: format_warnings

    shell:
    '''
    sanity_checks.py -m !{mapping_table}
    '''

}