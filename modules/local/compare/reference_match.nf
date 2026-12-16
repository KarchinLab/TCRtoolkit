// Cross-study comparison: the run's clonotypes found in an external reference clone table
// (--reference_clonotypes). Matches on the TCR beta chain, adding V/J genes and CDR3 alpha
// when the data have them; see bin/reference_match.py for the accepted columns.
process REFERENCE_MATCH {
    label 'process_low'

    input:
    path concat_cdr3_sorted
    path samplesheet
    path reference_clonotypes
    // Single-cell paired_clones.tsv (alpha/beta pairs), or NO_FILE (bulk).
    path paired_clones

    output:
    path "reference_matches.tsv",         emit: matches
    path "reference_overlap_summary.tsv", emit: summary
    path "reference_sample_metadata.tsv", emit: sample_metadata
    path "per_sample/*",                  emit: per_sample, optional: true

    script:
    def paired = (paired_clones.name != 'NO_FILE') ? "--paired ${paired_clones}" : ""
    """
    reference_match.py \\
        --concat ${concat_cdr3_sorted} \\
        --samplesheet ${samplesheet} \\
        --reference ${reference_clonotypes} \\
        ${paired} \\
        --subject-col '${params.subject_col}' \\
        --match-key '${params.reference_match_key}'
    """

    stub:
    """
    touch reference_matches.tsv reference_overlap_summary.tsv reference_sample_metadata.tsv
    """
}
