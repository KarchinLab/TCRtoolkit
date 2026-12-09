// Cross-study comparison: the run's clonotypes found in external reference clonotype sets
// (--reference_samplesheet). Exact matching on --reference_match_key; see
// bin/reference_match.py for the accepted reference formats.
process REFERENCE_MATCH {
    label 'process_low'

    input:
    path concat_cdr3_sorted
    path samplesheet
    // The reference samplesheet, and the tables it lists in row order. Each table stages in
    // its own numbered directory (reference/1/, reference/2/, ...) so that tables with the
    // same file name from different directories do not collide; reference_match.py finds
    // row n at reference/n/<file name>.
    path reference_samplesheet, stageAs: 'reference_sheet/*'
    path reference_files, stageAs: 'reference/?/*'

    output:
    path "reference_matches.tsv",         emit: matches
    path "reference_overlap_summary.tsv", emit: summary
    path "per_sample/*",                  emit: per_sample, optional: true

    script:
    """
    reference_match.py \\
        --concat ${concat_cdr3_sorted} \\
        --samplesheet ${samplesheet} \\
        --reference ${reference_samplesheet} \\
        --staged-dir reference \\
        --subject-col '${params.subject_col}' \\
        --match-key '${params.reference_match_key}'
    """

    stub:
    """
    touch reference_matches.tsv reference_overlap_summary.tsv
    """
}
