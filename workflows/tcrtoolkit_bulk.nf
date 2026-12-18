
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT LOCAL MODULES/SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { INPUT_CHECK }         from '../subworkflows/local/input_check'
include { CONVERT }             from '../subworkflows/local/convert'
include { VALIDATE_PARAMS }     from '../subworkflows/local/validate_params'
include { ANNOTATE_INGEST }     from '../subworkflows/local/annotate'
include { BULKTCR_ANALYSIS }    from '../subworkflows/local/bulktcr_analysis'
include { CLONOTYPE_CLUSTERING } from '../subworkflows/local/clonotype_clustering'
include { BULK_TO_EXPORT }      from '../modules/bridges/bulk_to_export'
include { MASTER_SUMMARY_SW }   from '../subworkflows/scratch/master_summary'
include { REPORT }              from '../subworkflows/local/report'
include { REPORT_BUNDLE }       from '../modules/bridges/report_bundle'
include { RESULTS_EXPORT }      from '../modules/local/export_results'
include { TCR_TRACKING }        from '../modules/local/tcr_tracking'
include { PIPELINE_PROVENANCE } from '../modules/local/provenance'

// Cirro's forms pass project_name as "" when the field is left empty, which overrides the
// config default. An empty name would make every report look for its tables in "/<dir>".
def projectName() { params.project_name?.toString()?.trim() ?: 'tcrtoolkit' }

// Run identity for <outdir>/pipeline_info/run_metadata.yml. workflow.revision is the
// branch or tag asked for and workflow.commitId is what that resolved to, so both are
// recorded: only the commit identifies the code when the revision is a moving branch.
def provenanceJson() {
    def info = [
        pipeline          : workflow.manifest.name ?: 'karchinlab/TCRtoolkit',
        pipeline_version  : workflow.manifest.version ?: 'unspecified',
        pipeline_revision : workflow.revision ?: 'local checkout',
        git_commit        : workflow.commitId ?: 'not a git checkout',
        script_id         : workflow.scriptId,
        repository        : workflow.repository ?: 'local',
        run_name          : workflow.runName,
        session_id        : workflow.sessionId?.toString(),
        nextflow_version  : workflow.nextflow.version?.toString(),
        container_engine  : workflow.containerEngine ?: 'none',
        container         : params.container,
        sc_container      : params.sc_container,
        profile           : workflow.profile,
        command_line      : workflow.commandLine,
        launch_dir        : workflow.launchDir?.toString(),
        work_dir          : workflow.workDir?.toString(),
        project_dir       : workflow.projectDir?.toString(),
        user_name         : workflow.userName,
        start_time        : workflow.start?.toString(),
        resumed           : workflow.resume
    ]
    return groovy.json.JsonOutput.toJson(info)
}



def enabled(x) { x == null || x == true }

// Tables RESULTS_EXPORT joins into results/, picked by name (everything else is left out),
// collected sorted so the task hash does not depend on the order upstream tasks finished.
def resultsInputs(ch) {
    def names = ['clonotypes.csv', 'expanded_clones_summary.csv', 'contracting_clones_summary.csv',
                 'detailed_comparisons_expansion.csv', 'detailed_comparisons_contraction.csv',
                 'sample_stats.csv', 'overlap_samples.tsv', 'olga_pgen.tsv', 'concatenated_cdr3_sorted.tsv',
                 'tcr_tracking.tsv']
    ch.flatten().filter { f -> f.name in names || f.name.endsWith('.vdjmatch.txt') }
        .unique { f -> f.name }.collect(sort: true).ifEmpty([])
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/


workflow TCRTOOLKIT_BULK {

    // ── Run provenance (always, both routes) ──────────────────────────────
    // Pipeline revision, resolved params and container tool versions to
    // <outdir>/pipeline_info/. A results set that cannot say which code and which
    // package versions produced it cannot be written up.
    PIPELINE_PROVENANCE(channel.value(provenanceJson()))
    VALIDATE_PARAMS()

    println("Running TCRTOOLKIT_BULK workflow...")

    // .toBoolean(): CLI overrides can arrive as the string "false", which is truthy in Groovy.
    def levels = []
    if (params.run_sample?.toString()?.toBoolean() ?: false) levels << 'sample'
    if (params.run_compare?.toString()?.toBoolean() ?: false) levels << 'compare'
    if (params.run_patient?.toString()?.toBoolean() ?: false) levels << 'patient'
    if (params.run_convert?.toString()?.toBoolean() ?: false) levels << 'convert'

    def input_format = params.input_format.toLowerCase()

    // Validate
    def run_workflow = true
    if (params.workflow_level) {
        println("[WARN] workflow_level is set for deprecation, please use run_<level> flags. Overriding flags with workflow_level.")
        levels = params.workflow_level.toLowerCase().tokenize(',')
    }

    if (levels.contains('convert') && input_format != 'adaptive') {
        println("\u001B[33m[WARN]\u001B[0m To run Convert workflow, please specify a valid convertible --input_format (adaptive)")
        if (!levels.contains('sample') && !levels.contains('compare')) {
            run_workflow = false
        }
    }

    if (run_workflow && levels.contains('patient')) {
        def samplesheet_header = file(params.samplesheet).readLines().first().split(',')
        def has_patient = samplesheet_header.contains('patient')

        if (!has_patient) {
            println("\u001B[33m[WARN]\u001B[0m Patient workflow was specified but metadata was not found in samplesheet; please specify patient IDs for samples using the 'patient' column or remove 'patient' from workflow_level.")
            run_workflow = false
        }
    }

    if (run_workflow) {
        // Checking input tables
        INPUT_CHECK( file(params.samplesheet) )

        if (input_format == 'adaptive') {
            CONVERT(INPUT_CHECK.out.sample_map, input_format)
            sample_map_final = CONVERT.out
        } else {
            sample_map_final = INPUT_CHECK.out.sample_map
        }

        // [meta, file] pairs for template_discovery_brief.qmd's VDJdb section.
        def convert_files = (input_format == 'adaptive')
            ? CONVERT.out.collect(flat: false)
            : INPUT_CHECK.out.sample_map.collect(flat: false)

        // Bulk reports are sample-centric. Compare- and patient-dependent sections are
        // added only when those workflow levels are present. Change this once reports do
        // not always require sample workflow.
        def run_reports = levels.contains('sample') && enabled(params.run_reports)

        // --- Main Analysis ---
        if (levels.intersect(['sample','patient','compare'])) {
            ANNOTATE_INGEST( sample_map_final )

            BULKTCR_ANALYSIS(
                ANNOTATE_INGEST.out.processed_samples,
                ANNOTATE_INGEST.out.per_sample_stats,
                ANNOTATE_INGEST.out.concat_cdr3,
                levels,
                run_reports,
                convert_files,
                channel.value(file(params.samplesheet)),
                channel.value(file("${projectDir}/assets/NO_FILE")),
                true
            )

            // --- Clonotype export -> cluster mapping -> consensus ---
            // The same downstream chain the single-cell modality runs, after the cohort
            // comparison. There is no GEX object, so it runs on a clonotype-level export
            // (one row per sample x clonotype; bulk counts are reads/templates, too many to
            // expand into one row each).
            // Needs SAMPLE (TCRdist3) and/or PATIENT (GIANA, GLIPH2) for anything to cluster.
            def nofile = file("${projectDir}/assets/NO_FILE")
            def ch_project_name = channel.value(projectName())
            def has_clusters = levels.contains('sample') || levels.contains('patient')
            def run_clustering = levels.contains('compare') && has_clusters && enabled(params.run_clonotype_clustering)
            def rep_export       = channel.empty()
            def rollup_tables    = channel.value([])
            def consensus_tables = channel.empty()
            def consensus_report = channel.empty()
            if (run_clustering) {
                BULK_TO_EXPORT(
                    BULKTCR_ANALYSIS.out.concat_cdr3_sorted,
                    file(params.samplesheet),
                    'clonotype'
                )

                CLONOTYPE_CLUSTERING(
                    channel.value(nofile),
                    false,
                    BULK_TO_EXPORT.out.export_cells,
                    BULKTCR_ANALYSIS.out.giana_clusters,
                    BULKTCR_ANALYSIS.out.gliph2_cluster_details,
                    BULKTCR_ANALYSIS.out.tcrdist_cluster_map,
                    channel.value(nofile),
                    ch_project_name
                )
                rep_export       = CLONOTYPE_CLUSTERING.out.rep_export
                rollup_tables    = CLONOTYPE_CLUSTERING.out.rollup_tables
                consensus_tables = CLONOTYPE_CLUSTERING.out.consensus_tables
                consensus_report = CLONOTYPE_CLUSTERING.out.consensus_report
            }

            // --- Each sample's clonotypes and molecules before / after the productive filter ---
            def tcr_tracking = channel.empty()
            if (enabled(params.run_results_export) || run_reports) {
                TCR_TRACKING(
                    ANNOTATE_INGEST.out.pre_filter_stats_all.collect(),
                    channel.value(file(params.samplesheet)),
                    'bulk'
                )
                tcr_tracking = TCR_TRACKING.out.tracking
            }

            // --- results/: the core tables every report figure is drawn from ---
            // Written with or without the report notebooks (--run_reports false).
            if (enabled(params.run_results_export)) {
                RESULTS_EXPORT(
                    resultsInputs(channel.empty().mix(
                        tcr_tracking,
                        BULKTCR_ANALYSIS.out.clonal_dynamics_files,
                        BULKTCR_ANALYSIS.out.sample_stats,
                        BULKTCR_ANALYSIS.out.repertoire_tables,
                        BULKTCR_ANALYSIS.out.cdr3_pgen,
                        BULKTCR_ANALYSIS.out.vdjdb_files,
                        BULKTCR_ANALYSIS.out.concat_cdr3_sorted)),
                    rep_export.ifEmpty(nofile),
                    channel.value(nofile), channel.value(nofile), channel.value(nofile), channel.value(nofile),
                    channel.value(file(params.samplesheet)),
                    channel.fromPath("${projectDir}/bin/export_results.py", checkIfExists: true),
                    ch_project_name
                )
            }

            // --- Report notebooks ---
            // The bundle carries the run-level tables (sample statistics, sharing, repertoire,
            // clustering roll-ups); the single-cell modules contribute nothing on this route.
            def discovery_md = channel.empty()
            if (run_reports) {
                REPORT_BUNDLE(
                    rep_export.collect().ifEmpty([]),
                    channel.value([]), channel.value([]),
                    channel.empty()
                        .mix(BULKTCR_ANALYSIS.out.sample_stats, BULKTCR_ANALYSIS.out.v_family, BULKTCR_ANALYSIS.out.j_family,
                             tcr_tracking)
                        .collect().ifEmpty([]),
                    BULKTCR_ANALYSIS.out.shared_cdr3.mix(BULKTCR_ANALYSIS.out.selection_files).flatten().collect().ifEmpty([]),
                    BULKTCR_ANALYSIS.out.repertoire_tables.flatten().collect().ifEmpty([]),
                    channel.value([]), channel.value([]),
                    consensus_tables.flatten().collect().ifEmpty([]),
                    rollup_tables,
                    channel.value([]), channel.value([]),
                    'bulk'
                )
                REPORT(
                    BULKTCR_ANALYSIS.out.reports,
                    channel.value(file(params.samplesheet)),
                    REPORT_BUNDLE.out.bundle,
                    'bulk'
                )
                discovery_md = REPORT.out.discovery_md
            }

            // --- Master Summary ---
            if (run_clustering && enabled(params.run_master_summary)) {
                MASTER_SUMMARY_SW(
                    channel.value(nofile),
                    rep_export,
                    // Run-level tables for the pipeline walkthrough (no VDJ QC or pseudobulk
                    // gate on the bulk route - those steps report themselves as not run).
                    channel.value([]), channel.value([]),
                    channel.empty()
                        .mix(BULKTCR_ANALYSIS.out.sample_stats, BULKTCR_ANALYSIS.out.v_family,
                             BULKTCR_ANALYSIS.out.j_family, tcr_tracking)
                        .collect().ifEmpty([]),
                    BULKTCR_ANALYSIS.out.shared_cdr3.mix(BULKTCR_ANALYSIS.out.selection_files)
                        .flatten().collect().ifEmpty([]),
                    BULKTCR_ANALYSIS.out.repertoire_tables.flatten().collect().ifEmpty([]),
                    rollup_tables,
                    channel.value([]),
                    channel.value([]),
                    consensus_tables.flatten().collect().ifEmpty([]),
                    channel.value([]),
                    channel.value([]),
                    BULKTCR_ANALYSIS.out.compartment_tables.map { l -> l ?: [] },
                    BULKTCR_ANALYSIS.out.reference_tables.map { l -> l ?: [] },
                    discovery_md.ifEmpty(nofile).first(),
                    consensus_report.collect().ifEmpty([nofile]),
                    ch_project_name
                )
            }
        }
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
