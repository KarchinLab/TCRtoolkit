
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT LOCAL MODULES
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { TCRSHARING_CALC } from '../../modules/local/compare/tcrsharing'
include { OLGA_MERGE as TCRSHARING_OLGA_MERGE } from '../../modules/local/olga'
include { CLONAL_DYNAMICS } from '../../modules/local/compare/clonal_dynamics'
include { LONGITUDINAL_CHECK } from '../../modules/local/compare/longitudinal_check'
include { SELECTION_TEST } from '../../modules/local/compare/selection_test'
include { COMPARTMENT_OVERLAP } from '../../modules/local/compare/compartment_overlap'
include { REFERENCE_MATCH } from '../../modules/local/compare/reference_match'

// A reference samplesheet lists its tables in a `file` column, relative to the sheet or
// absolute; anything else is a single reference table and stages on its own.
def isReferenceSheet(sheet) {
    // Split the header as CSV does, so quoted names ("study","file") are recognised.
    def header = sheet.readLines().first().replace('\uFEFF', '')
    header.split(/,(?=(?:[^"]*"[^"]*")*[^"]*$)/)*.trim()*.replaceAll(/^"|"$/, '').contains('file')
}

def resolveReference(sheet, String path) {
    def p = path.trim()
    file((p.startsWith('/') || p.contains('://')) ? p : sheet.parent.resolve(p).toString(), checkIfExists: true)
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN SUBWORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow COMPARE {
    take:
    concat_cdr3_sorted
    cdr3_pgen
    samplesheet     // bulk-style samplesheet (patient / timepoint / origin per sample)

    main:
    TCRSHARING_OLGA_MERGE (concat_cdr3_sorted, cdr3_pgen)

    TCRSHARING_CALC(
        TCRSHARING_OLGA_MERGE.out.concat_cdr3_pgen
    )

    // Clonal dynamics compares timepoints: without a patient sampled at two or more it is
    // skipped (no process, no tables), and the reports leave its sections out.
    LONGITUDINAL_CHECK( samplesheet, false )
    ch_longitudinal = LONGITUDINAL_CHECK.out.flag.map { it.trim() == 'true' }
    CLONAL_DYNAMICS(
        concat_cdr3_sorted.combine(ch_longitudinal).filter { _concat, ok -> ok }.map { concat, _ok -> concat },
        samplesheet
    )

    // Clonotype sharing between each patient's compartments (e.g. tumor / blood). Writes
    // header-only tables and a status line when there is nothing to compare.
    COMPARTMENT_OVERLAP(
        concat_cdr3_sorted,
        samplesheet
    )

    // Optional cross-study comparison against external reference clonotype sets: off by
    // default, opt in with --run_reference_match true plus --reference_samplesheet.
    def ch_reference_tables = channel.value([])
    def run_reference = params.run_reference_match?.toString()?.toBoolean() ?: false
    if (run_reference && !params.reference_samplesheet) {
        error("--run_reference_match true needs --reference_samplesheet (the reference clonotype sets to compare against).")
    }
    if (!run_reference && params.reference_samplesheet) {
        log.warn("--reference_samplesheet is set but --run_reference_match is false: the cross-study comparison is skipped.")
    }
    if (run_reference) {
        def ref_sheet = file(params.reference_samplesheet, checkIfExists: true)
        def ref_files = isReferenceSheet(ref_sheet)
            ? channel.fromPath(ref_sheet)
                .splitCsv(header: true)
                .map { row -> resolveReference(ref_sheet, row.file) }
                .collect()
            : channel.value([])
        REFERENCE_MATCH(
            concat_cdr3_sorted,
            samplesheet,
            ref_sheet,
            ref_files
        )
        ch_reference_tables = REFERENCE_MATCH.out.matches
            .mix(REFERENCE_MATCH.out.summary)
            .collect()
    }

    def ch_selection = channel.empty()
    if (params.run_selection_test) {
        SELECTION_TEST(
            TCRSHARING_OLGA_MERGE.out.concat_cdr3_pgen,
            samplesheet,
            file(params.selection_anchors)
        )
        ch_selection = SELECTION_TEST.out.results
            .mix(SELECTION_TEST.out.summary, SELECTION_TEST.out.calibration)
    }

    emit:
        shared_cdr3 = TCRSHARING_CALC.out.shared_cdr3
        selection_files = ch_selection
        clonal_dynamics_files = CLONAL_DYNAMICS.out.clonotypes
            .mix(CLONAL_DYNAMICS.out.detailed_expansion)
            .mix(CLONAL_DYNAMICS.out.detailed_contraction)
            .mix(CLONAL_DYNAMICS.out.expanded_summary)
            .mix(CLONAL_DYNAMICS.out.contracting_summary)
            .mix(CLONAL_DYNAMICS.out.expansion_counts)
            .mix(CLONAL_DYNAMICS.out.contraction_counts)
            .collect()
            .ifEmpty([])
        compartment_tables = COMPARTMENT_OVERLAP.out.summary
            .mix(COMPARTMENT_OVERLAP.out.flow)
            .mix(COMPARTMENT_OVERLAP.out.shared_clones)
            .mix(COMPARTMENT_OVERLAP.out.status)
            .mix(COMPARTMENT_OVERLAP.out.samples)
            .collect()
        reference_tables = ch_reference_tables
}