// Decides whether the samplesheet has a longitudinal design (a patient with two or more
// timepoints). Clonal dynamics and clonal plasticity compare timepoints and are skipped
// when it does not. Emits the string `true` or `false`.
process LONGITUDINAL_CHECK {
    label 'process_low'

    input:
    path samplesheet, stageAs: 'longitudinal_check_samplesheet.csv'
    val origin_optional

    output:
    stdout emit: flag

    script:
    """
    has_longitudinal.py \\
        --samplesheet ${samplesheet} \\
        --subject-col '${params.subject_col}' \\
        --timepoint-col '${params.timepoint_col}' \\
        ${origin_optional ? '--origin-optional' : ''}
    """
}
