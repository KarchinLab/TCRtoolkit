/*
 * TCRTOOLKIT_SC — single-cell TCR modality (integrated).
 *
 * Unified spine (see IMPLEMENTATION_SPEC.md §1.3). Both routes converge after their
 * pseudobulk step into: PSEUDOBULK_QC → ANNOTATE → full shared bulk engine
 * (SAMPLE + REPERTOIRE_METRICS + PATIENT + COMPARE + report notebooks) →
 * CLONOTYPE_CLUSTERING (shared with bulk) → summary. REPERTOIRE_METRICS counts paired
 * clones (paired_clones.tsv from the route's bridge) rather than beta CDR3s.
 *
 *   Full SC   (--input_annotated_object provided):
 *     VDJ_QC → TCELL_INTEGRATION → SC_TO_CDR3 (phenotype pseudobulk)
 *            + VDJ_TO_BULK for libraries with no cells in the GEX object
 *            → PSEUDOBULK_QC → ANNOTATE
 *            → SAMPLE + PATIENT + COMPARE + report notebooks   (shared engine, every library)
 *            → CONGA                                            (GEX-only)
 *            → MERGE_CELL_EXPORTS (GEX cells + VDJ-only cells)
 *            → CLUSTER_TO_SC → CONSENSUS → CLUSTER_ROLLUP       (shared, on the Seurat;
 *                                                                consensus adds CoNGA)
 *            → TCRI                                             (GEX-only)
 *            → MASTER_SUMMARY (full)
 *     Libraries without GEX get every TCR-only analysis (generation probability, sharing,
 *     GIANA / GLIPH2 / TCRdist3, consensus, dynamics, compartments); the GEX analyses
 *     (cell states, CoNGA, TCRi, plasticity, marker expression) cover the GEX libraries.
 *
 *   VDJ-only  (--input_annotated_object absent):
 *     VDJ_QC → VDJ_TO_BULK (pseudobulk from contigs)
 *            → PSEUDOBULK_QC → ANNOTATE
 *            → SAMPLE + PATIENT + COMPARE + report notebooks   (shared engine)
 *            → BULK_TO_EXPORT (per-cell export from clonotypes)
 *            → CLUSTER_TO_SC → CONSENSUS → CLUSTER_ROLLUP       (shared, table-only)
 *            → MASTER_SUMMARY (CoNGA-excluded)
 *            (only TCELL_INTEGRATION / CONGA / TCRI are skipped — they need the GEX substrate)
 */

// ── Single-cell subworkflows (SCRATCH) ────────────────────────────────────
include { VDJ_QC_SW }            from '../subworkflows/scratch/vdj_qc.nf'
include { TCELL_INTEGRATION_SW } from '../subworkflows/scratch/tcell_integration.nf'
include { CONGA_SW }             from '../subworkflows/scratch/conga.nf'
include { TCRI_SW }             from '../subworkflows/scratch/tcri.nf'
include { MASTER_SUMMARY_SW }    from '../subworkflows/scratch/master_summary.nf'

// ── Bridges (SC ↔ bulk-engine schema conversion) ──────────────────────────
include { SC_TO_CDR3_SW }        from '../subworkflows/bridges/sc_to_cdr3.nf'
include { VDJ_TO_BULK_SW }       from '../subworkflows/bridges/vdj_to_bulk.nf'
include { SC_SAMPLE_STATS }      from '../modules/bridges/sc_sample_stats.nf'
include { SC_REPORT_SAMPLESHEET } from '../modules/bridges/sc_report_samplesheet.nf'
include { CLONAL_PLASTICITY } from '../modules/bridges/clonal_plasticity.nf'
include { LONGITUDINAL_CHECK } from '../modules/local/compare/longitudinal_check.nf'
include { REPORT_BUNDLE }        from '../modules/bridges/report_bundle.nf'
include { BULK_TO_EXPORT }       from '../modules/bridges/bulk_to_export.nf'
include { MERGE_CELL_EXPORTS }   from '../modules/bridges/merge_cell_exports.nf'
include { MERGE_VDJ_OBJECT }     from '../modules/bridges/merge_vdj_object.nf'
include { SC_MARKER_EXPRESSION } from '../modules/bridges/sc_marker_expression.nf'
include { RESULTS_EXPORT }       from '../modules/local/export_results.nf'
include { TCR_TRACKING }         from '../modules/local/tcr_tracking.nf'
include { PIPELINE_PROVENANCE }  from '../modules/local/provenance.nf'

// ── Shared bulk-TCR analysis engine (main/local — unchanged behavior) ─────
include { PSEUDOBULK_QC_SW }  from '../subworkflows/local/pseudobulk_qc.nf'
include { BULKTCR_ANALYSIS }  from '../subworkflows/local/bulktcr_analysis.nf'
include { CLONOTYPE_CLUSTERING } from '../subworkflows/local/clonotype_clustering.nf'
include { REPORT }            from '../subworkflows/local/report.nf'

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



// A workflow-local `def enabled = { x -> ... }` closure isn't visible from
// inside nested if-blocks under this Nextflow version's strict-syntax parser
// ("`enabled` is not defined") - a plain top-level function is.
def enabled(x) { x == null || x == true }

// Tables RESULTS_EXPORT joins into results/, picked by name (everything else is left out),
// collected sorted so the task hash does not depend on the order upstream tasks finished.
def resultsInputs(ch) {
    def names = ['clonotypes.csv', 'expanded_clones_summary.csv', 'contracting_clones_summary.csv',
                 'detailed_comparisons_expansion.csv', 'detailed_comparisons_contraction.csv',
                 'sample_stats.csv', 'overlap_samples.tsv', 'olga_pgen.tsv', 'concatenated_cdr3_sorted.tsv',
                 'tcr_tracking.tsv', 'vdj_qc_filter_attrition.tsv']
    ch.flatten().filter { f -> f.name in names || f.name.endsWith('.vdjmatch.txt') }
        .unique { f -> f.name }.collect(sort: true).ifEmpty([])
}

// Pull a named file out of a module's collected tables/ channel, falling back to NO_FILE
// so a route where that module did not run still supplies something the report can read
// as "absent" (0 bytes).
// Large VDJ_QC tables are published gzipped (save_table_safe writes <name>.tsv.gz above
// 250k rows); callers still name them plainly, and every reader downstream - fread(),
// pandas.read_csv() - decompresses by extension, so either file satisfies the request.
def pickFile(ch, fname, nofile) {
    ch.flatten().filter { it.name == fname || it.name == "${fname}.gz" }.first().ifEmpty(nofile)
}

// Same with a second source. concat() preserves order, so .first() deterministically
// prefers the primary file and falls back otherwise - unlike mix(), which would race.
def pickFileOr(ch, fname, alt, nofile) {
    ch.flatten().filter { it.name == fname || it.name == "${fname}.gz" }.concat(alt).first().ifEmpty(nofile)
}

workflow TCRTOOLKIT_SC {

    // ── Run provenance (always, both routes) ──────────────────────────────
    // Pipeline revision, resolved params and container tool versions to
    // <outdir>/pipeline_info/. A results set that cannot say which code and which
    // package versions produced it cannot be written up.
    PIPELINE_PROVENANCE(channel.value(provenanceJson()))

    def nofile  = file("${projectDir}/assets/NO_FILE")

    // ── Mandatory inputs (both routes) ────────────────────────────────────
    if (!params.input_vdj_contigs) error "Please provide --input_vdj_contigs"
    if (!params.sample_sheet)      error "Please provide --sample_sheet"

    def vdjOnly = (!params.input_annotated_object ||
                    params.input_annotated_object == '' ||
                    params.input_annotated_object.endsWith('NO_FILE'))

    if (vdjOnly) {
        log.info "==> VDJ-only mode: no GEX annotated object provided. " +
                 "TCELL_INTEGRATION / CONGA / TCRI will be skipped."
    }

    ch_sample_sheet  = channel.fromPath(params.sample_sheet, checkIfExists: true)
    ch_project_name  = channel.value(projectName())
    ch_annotated_obj = vdjOnly
        ? channel.fromPath("${projectDir}/assets/NO_FILE")
        : channel.fromPath(params.input_annotated_object, checkIfExists: true)

    // ── Step 1: VDJ QC (both routes) ──────────────────────────────────────
    vdj_qc_out = VDJ_QC_SW( ch_sample_sheet, ch_project_name, ch_annotated_obj )

    // VDJ QC tables/figures kept for the Master Summary (full-SC route)
    def vdj_qc_per_sample_compact         = vdj_qc_out.qc_tables.flatten().filter { f -> f.name == 'vdj_qc_per_sample_compact.tsv'      }.ifEmpty(nofile)
    def vdj_qc_before_after_summary       = vdj_qc_out.qc_tables.flatten().filter { f -> f.name == 'qc_contigs_before_after_summary.tsv' }.ifEmpty(nofile)
    def vdj_qc_sample_sheet_resolved      = vdj_qc_out.qc_tables.flatten().filter { f -> f.name == 'sample_sheet_resolved.tsv'           }.ifEmpty(nofile)
    def vdj_qc_clone_rank_abundance       = vdj_qc_out.qc_tables.flatten().filter { f -> f.name == 'clone_rank_abundance.tsv'            }.ifEmpty(nofile)
    def vdj_qc_before_after_retention_fig = vdj_qc_out.qc_figures.flatten().filter { f -> f.name == 'qc_before_after_retention.png'      }.ifEmpty(nofile)
    def vdj_qc_pairing_bar_fig            = vdj_qc_out.qc_figures.flatten().filter { f -> f.name == 'pairing_bar_by_sample.png'          }.ifEmpty(nofile)
    def vdj_qc_clone_rank_abundance_fig   = vdj_qc_out.qc_figures.flatten().filter { f -> f.name == 'clone_rank_abundance.png'           }.ifEmpty(nofile)
    def vdj_qc_multiple_chains_fig        = vdj_qc_out.qc_figures.flatten().filter { f -> f.name == 'multiple_chains_by_sample.png'      }.ifEmpty(nofile)

    // ── Step 2: pseudobulk → clonotype table (route-specific source) ──────
    def sc_samplesheet = nofile
    def vdj_only_cells = channel.value(nofile)   // VDJ+GEX route: cells of libraries without GEX
    if (vdjOnly) {
        VDJ_TO_BULK_SW( vdj_qc_out.contigs_after_qc, channel.value(nofile) )
        pseudobulk_map = VDJ_TO_BULK_SW.out.sample_map
        sc_samplesheet = VDJ_TO_BULK_SW.out.samplesheet_utf8
        paired_clones  = VDJ_TO_BULK_SW.out.paired_clones
        pseudobulk_cells = VDJ_TO_BULK_SW.out.cells_tracking
    } else {
        tcell_out = TCELL_INTEGRATION_SW(
            vdj_qc_out.contigs_after_qc, ch_annotated_obj, ch_project_name
        )
        SC_TO_CDR3_SW( tcell_out.export_cells )

        // Libraries with no cells in the GEX object are left out of TCELL_INTEGRATION's
        // export. Pseudobulk them from their VDJ contigs instead, so they still run through
        // every TCR-only analysis; the GEX export says which libraries it already covers.
        VDJ_TO_BULK_SW( vdj_qc_out.contigs_after_qc, tcell_out.export_cells )
        pseudobulk_map = SC_TO_CDR3_SW.out.sample_map
            .mix(VDJ_TO_BULK_SW.out.sample_map.map { meta, f -> [meta + [phenotype: ''], f] })
        // Both write sample / clone_id / n_cells; stack them under one header.
        paired_clones  = SC_TO_CDR3_SW.out.paired_clones
            .mix(VDJ_TO_BULK_SW.out.paired_clones)
            .collectFile(name: 'paired_clones.tsv', keepHeader: true, skip: 1, sort: { f -> f.name })
        vdj_only_cells = VDJ_TO_BULK_SW.out.cells_export.ifEmpty(nofile)
        // Cells in / out of the beta pseudobulk: GEX libraries and libraries without GEX.
        pseudobulk_cells = SC_TO_CDR3_SW.out.cells_tracking
            .mix(VDJ_TO_BULK_SW.out.cells_tracking)
            .collectFile(name: 'pseudobulk_cells.tsv', keepHeader: true, skip: 1, sort: { f -> f.name })
    }

    // ── Step 2b: merged per-cell TCR object, pre- and post-QC ─────────────
    // Reads the contig tables directly, so it conserves EVERY receptor - including those
    // that never matched a GEX barcode and are therefore absent from the full-SC analysis
    // (which pseudobulks from the post-merge export). Runs after TCELL_INTEGRATION so it
    // can flag which receptors did match.
    mergedvdj_tables = channel.empty()
    if (enabled(params.run_merge_vdj_object)) {
        MERGE_VDJ_OBJECT(
            pickFile(vdj_qc_out.qc_tables, 'contigs_before_qc.tsv', nofile),
            pickFile(vdj_qc_out.qc_tables, 'contigs_after_qc.tsv',  nofile),
            channel.fromPath("${projectDir}/bin/merge_vdj_object.R", checkIfExists: true),
            vdjOnly ? channel.fromPath("${projectDir}/assets/NO_FILE") : tcell_out.export_cells,
            ch_project_name
        )
        mergedvdj_tables = MERGE_VDJ_OBJECT.out.pre_qc.mix(MERGE_VDJ_OBJECT.out.post_qc)
    }

    // ── Step 3: tcrtoolkit pseudobulk QC gate (both routes) ───────────────
    PSEUDOBULK_QC_SW( pseudobulk_map )

    // ── Step 4+5: shared bulk-TCR analysis engine (Option A — no truncation) ──
    // Synthesize the pre-filter-stats sidecar so SC data can use the shared engine's
    // 4-arg SAMPLE step.
    SC_SAMPLE_STATS( PSEUDOBULK_QC_SW.out.sample_map )

    // The report notebooks (QC / discovery brief / details) read a bulk-style samplesheet
    // (sample, alias, patient, timepoint, origin, file). Build one per QC-passing unit from
    // the pseudobulk meta + the user's SC sample sheet. For {sample}__{phenotype} units the
    // base sample is the unit name minus the phenotype suffix.
    def ch_units = PSEUDOBULK_QC_SW.out.sample_map
        .map { meta, f ->
            def unit  = meta.sample.toString()
            def phen  = (meta.phenotype ?: '').toString()
            def base  = (phen && unit.endsWith("__${phen}")) ? unit[0..<(unit.length() - phen.length() - 2)] : unit
            [unit, base, (meta.patient_id ?: '').toString(), phen, f.name].join('\t')
        }
        .collectFile(name: 'report_units.tsv', newLine: true, sort: true,
                     seed: ['unit', 'sample', 'patient_id', 'phenotype', 'file'].join('\t'))
    SC_REPORT_SAMPLESHEET(
        ch_units,
        params.sample_sheet ? file(params.sample_sheet) : nofile,
        vdjOnly ? channel.value(nofile) : tcell_out.export_cells
    )
    def report_samplesheet = SC_REPORT_SAMPLESHEET.out.samplesheet.first()

    // The discovery brief's VDJdb section reads each unit's clonotype table, staged as
    // <sample>_airr.tsv (the same [meta, file] pairs bulk passes from CONVERT).
    def report_clonotype_files = PSEUDOBULK_QC_SW.out.sample_map.collect(flat: false).ifEmpty([])

    BULKTCR_ANALYSIS(
        PSEUDOBULK_QC_SW.out.sample_map,
        SC_SAMPLE_STATS.out.pre_filter_stats,
        PSEUDOBULK_QC_SW.out.concat_cdr3,
        ['sample', 'patient', 'compare'],
        enabled(params.run_reports),
        report_clonotype_files,
        report_samplesheet,
        // Single-cell repertoire metrics count paired clones in cells, not beta CDR3s.
        paired_clones.first(),
        // TCRpheno predicts phenotype from the TCR; with a GEX object it is measured instead.
        vdjOnly
    )

    def concat_cdr3_sorted = BULKTCR_ANALYSIS.out.concat_cdr3_sorted

    // ── Step 6: clonotype export → cluster mapping → consensus → rollups ─────
    // Shared with the bulk modality (CLONOTYPE_CLUSTERING). With a GEX object it maps
    // clusters onto the Seurat; without one it works on a per-cell export synthesised
    // from the pseudobulk.
    conga_report     = channel.empty()
    // Collected tables/ per module for the Master Summary; stay empty where skipped.
    tcell_tables     = channel.empty()
    conga_tables     = channel.empty()
    tcri_tables      = channel.empty()
    tcri_report      = channel.empty()

    if (vdjOnly) {
        BULK_TO_EXPORT( concat_cdr3_sorted, sc_samplesheet, 'cell' )
    } else {
        tcell_tables = tcell_out.tables
        if (enabled(params.run_plasticity)) {
            // Plasticity compares timepoints: skipped when no patient has two or more.
            LONGITUDINAL_CHECK( report_samplesheet, true )
            plasticity_cells = tcell_out.export_cells
                .combine( LONGITUDINAL_CHECK.out.flag.map { it.trim() == 'true' } )
                .filter { _cells, ok -> ok }
                .map { cells, _ok -> cells }
            CLONAL_PLASTICITY( plasticity_cells, report_samplesheet )
            tcell_tables = tcell_tables.mix(CLONAL_PLASTICITY.out.table)
        }
        // Cluster mapping and consensus cover every library: GEX cells plus the cells of
        // libraries without GEX (no cell state). Cell-state analyses keep the GEX export.
        MERGE_CELL_EXPORTS( tcell_out.export_cells, vdj_only_cells )
    }
    def cluster_export = vdjOnly ? BULK_TO_EXPORT.out.export_cells : MERGE_CELL_EXPORTS.out.export_cells

    // CoNGA needs only the T-cell Seurat (not the sequence clusters), so it runs first: its
    // hit clusters are the fourth method of the consensus on this route.
    def conga_export = channel.value(nofile)
    if (!vdjOnly && enabled(params.run_conga)) {
        conga_out    = CONGA_SW( tcell_out.seurat_tcells_with_tcr, tcell_out.export_cells, ch_project_name )
        conga_report = conga_out.report_html
        conga_tables = conga_out.tables
        conga_export = conga_out.export_cells
    }

    CLONOTYPE_CLUSTERING(
        vdjOnly ? channel.value(nofile) : tcell_out.seurat_tcells_with_tcr,
        !vdjOnly,
        cluster_export,
        BULKTCR_ANALYSIS.out.giana_clusters,
        BULKTCR_ANALYSIS.out.gliph2_cluster_details,
        BULKTCR_ANALYSIS.out.tcrdist_cluster_map,
        conga_export,
        ch_project_name
    )
    consensus_report = CLONOTYPE_CLUSTERING.out.consensus_report
    consensus_tables = CLONOTYPE_CLUSTERING.out.consensus_tables
    rep_export       = CLONOTYPE_CLUSTERING.out.rep_export

    // ── Step 6b: GEX-only cell-level analyses ─────────────────────────────
    if (!vdjOnly) {
        def enriched_seurat = CLONOTYPE_CLUSTERING.out.enriched_seurat

        // TCRi: immunogenicity scoring on the enriched Seurat. GEX-gated - it needs the
        // transcriptome object, so it cannot run on the VDJ-only route.
        if (enabled(params.run_tcri)) {
            tcri_out    = TCRI_SW( enriched_seurat, tcell_out.export_cells, ch_project_name )
            tcri_tables = tcri_out.tables
            tcri_report = tcri_out.report_html
        }
    }

    // ── Step 6c: compact artifacts first, reports render from them ────────
    // Marker expression is the only report input needing the GEX object: computed once
    // here, so MASTER_SUMMARY never loads the Seurat.
    def marker_table = channel.value(nofile)
    if (!vdjOnly) {
        SC_MARKER_EXPRESSION(
            tcell_out.seurat_tcells_with_tcr,
            tcell_out.export_cells,
            channel.fromPath("${projectDir}/bin/sc_marker_expression.R", checkIfExists: true),
            ch_project_name
        )
        marker_table = SC_MARKER_EXPRESSION.out.table
    }

    // Each sample's TCRs from the contigs to the analysed clonotype table, for results/
    // and the QC & Run Info report.
    def tcr_tracking = channel.empty()
    if (enabled(params.run_results_export) || enabled(params.run_reports)) {
        TCR_TRACKING(
            channel.empty().mix(
                vdj_qc_out.qc_tables.flatten().filter { f ->
                    f.name in ['qc_filter_attrition.tsv', 'vdj_qc_summary_before_after.tsv'] },
                pseudobulk_cells,
                PSEUDOBULK_QC_SW.out.qc_summary,
                PSEUDOBULK_QC_SW.out.inclusion
            ).collect(sort: true).ifEmpty([]),
            params.sample_sheet ? file(params.sample_sheet) : nofile,
            'singlecell'
        )
        tcr_tracking = TCR_TRACKING.out.tracking.mix(TCR_TRACKING.out.attrition)
    }

    // results/: the core tables every report figure is drawn from, written with or
    // without the report notebooks.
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
            rep_export,
            vdjOnly ? channel.value(nofile) : tcell_out.export_cells,
            conga_export,
            pickFile(tcri_tables, 'tcri_export_cells.tsv', nofile),
            marker_table,
            report_samplesheet,
            channel.fromPath("${projectDir}/bin/export_results.py", checkIfExists: true),
            ch_project_name
        )
    }

    // ── Step 7: report notebooks + MASTER_SUMMARY — BOTH routes ───────────
    // Repertoire metrics (diversity, clone-size bins, overlap, sharing) come from the
    // shared engine's REPERTOIRE_METRICS, on paired clones.
    def repertoire_tables = BULKTCR_ANALYSIS.out.repertoire_tables

    // ── Step 7a: report notebooks + their single-cell sections ───────────
    // The QC & Run Info / Discovery Brief / Details notebooks come from the shared engine;
    // each gets its run-level sections and its _sc_*.qmd section, reading the module tables
    // bundled here. The Discovery Brief comes back as markdown for the Master Summary.
    def discovery_md = channel.empty()
    if (enabled(params.run_reports)) {
        REPORT_BUNDLE(
            // The notebooks' per-cell base table: the GEX export on the full route (cell
            // states), the synthetic export on the VDJ-only route; consensus labels join on.
            (vdjOnly ? cluster_export : tcell_out.export_cells).mix(rep_export).unique().collect(),
            // Per-sample summaries only - the contig-level tables are large and unused.
            vdj_qc_out.qc_tables.flatten()
                .filter { f -> !(f.name.startsWith('contigs_') || f.name == 'clonotypes_all.tsv') }
                .collect().ifEmpty([]),
            channel.empty().mix(PSEUDOBULK_QC_SW.out.qc_summary, PSEUDOBULK_QC_SW.out.v_family,
                                PSEUDOBULK_QC_SW.out.inclusion)
                .collect().ifEmpty([]),
            channel.empty()
                .mix(BULKTCR_ANALYSIS.out.sample_stats, BULKTCR_ANALYSIS.out.v_family, BULKTCR_ANALYSIS.out.j_family,
                     tcr_tracking)
                .collect().ifEmpty([]),
            BULKTCR_ANALYSIS.out.shared_cdr3.mix(BULKTCR_ANALYSIS.out.selection_files).flatten().collect().ifEmpty([]),
            repertoire_tables.flatten().collect().ifEmpty([]),
            tcell_tables.flatten().collect().ifEmpty([]),
            mergedvdj_tables.flatten().collect().ifEmpty([]),
            consensus_tables.flatten().collect().ifEmpty([]),
            CLONOTYPE_CLUSTERING.out.rollup_tables,
            conga_tables.flatten().collect().ifEmpty([]),
            tcri_tables.flatten().collect().ifEmpty([]),
            vdjOnly ? 'vdj_only' : 'full'
        )
        REPORT( BULKTCR_ANALYSIS.out.reports, report_samplesheet, REPORT_BUNDLE.out.bundle,
                vdjOnly ? 'vdj_only' : 'full' )
        discovery_md = REPORT.out.discovery_md
    }

    if (enabled(params.run_master_summary)) {
        master_barrier = channel.empty()
            .mix(conga_report, consensus_report, tcri_report)
            .collect()
            .ifEmpty([nofile])

        MASTER_SUMMARY_SW(
            marker_table,
            rep_export,
            // Run-level tables for the pipeline walkthrough: the same per-module sets the
            // report notebooks get (REPORT_BUNDLE), so the walkthrough can quote each step's
            // headline numbers whether or not the notebooks ran.
            vdj_qc_out.qc_tables.flatten()
                .filter { f -> !(f.name.startsWith('contigs_') || f.name == 'clonotypes_all.tsv') }
                .collect().ifEmpty([]),
            channel.empty().mix(PSEUDOBULK_QC_SW.out.qc_summary, PSEUDOBULK_QC_SW.out.v_family,
                                PSEUDOBULK_QC_SW.out.inclusion)
                .collect().ifEmpty([]),
            channel.empty()
                .mix(BULKTCR_ANALYSIS.out.sample_stats, BULKTCR_ANALYSIS.out.v_family,
                     BULKTCR_ANALYSIS.out.j_family, tcr_tracking)
                .collect().ifEmpty([]),
            BULKTCR_ANALYSIS.out.shared_cdr3.mix(BULKTCR_ANALYSIS.out.selection_files)
                .flatten().collect().ifEmpty([]),
            repertoire_tables.flatten().collect().ifEmpty([]),
            CLONOTYPE_CLUSTERING.out.rollup_tables,
            tcell_tables.flatten().collect().ifEmpty([]),
            conga_tables.flatten().collect().ifEmpty([]),
            consensus_tables.flatten().collect().ifEmpty([]),
            tcri_tables.flatten().collect().ifEmpty([]),
            BULKTCR_ANALYSIS.out.clonal_dynamics_files.map { l -> l ?: [] },
            BULKTCR_ANALYSIS.out.compartment_tables.map { l -> l ?: [] },
            BULKTCR_ANALYSIS.out.reference_tables.map { l -> l ?: [] },
            discovery_md.ifEmpty(nofile).first(),
            master_barrier,
            ch_project_name
        )
    }
}
