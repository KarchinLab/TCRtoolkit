/*
 * TCR_TRACKING
 *
 * One row per sample following its TCRs through the run, from the counts the steps already
 * wrote (bin/tcr_tracking.py): single-cell input contigs/cells -> VDJ QC -> GEX barcode match
 * -> beta-chain pseudobulk -> pseudobulk QC gate; bulk input clonotypes/molecules ->
 * productive with a CDR3. RESULTS_EXPORT writes it to results/ and the QC & Run Info report
 * reads it from the report bundle.
 */
process TCR_TRACKING {
    tag "${params.project_name ?: 'tcrtoolkit'}"
    label 'process_single'
    container "${params.container}"
    publishDir enabled: false

    input:
    path tables,      stageAs: 'in/*'
    path samplesheet, stageAs: 'in_samplesheet.csv'
    val  mode

    output:
    path "tcr_tracking.tsv",            emit: tracking
    path "vdj_qc_filter_attrition.tsv", emit: attrition, optional: true

    script:
    // An empty NO_FILE samplesheet is ignored by the script.
    """
    tcr_tracking.py --indir in --mode ${mode} --samplesheet in_samplesheet.csv
    """
}
