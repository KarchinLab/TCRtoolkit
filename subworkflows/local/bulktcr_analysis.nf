
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT LOCAL SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { ANNOTATE } from './annotate'
include { SAMPLE }   from './sample'
include { PATIENT }  from './patient'
include { COMPARE }  from './compare'
include { REPERTOIRE_METRICS } from '../../modules/local/sample/repertoire_metrics'

// Cirro's forms pass project_name as "" when the field is left empty, which overrides the
// config default. An empty name would stage the report tables under "/<dir>".
def projectName() { params.project_name?.toString()?.trim() ?: 'tcrtoolkit' }


/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    BULKTCR_ANALYSIS

    The single shared bulk-TCR analysis engine. Both TCRTOOLKIT_BULK (bulk mode) and
    TCRTOOLKIT_SC (single-cell mode, on its pseudobulked data) invoke this
    subworkflow rather than importing ANNOTATE/SAMPLE/PATIENT/COMPARE individually.

    `levels` preserves TCRTOOLKIT_BULK's --workflow_level partial-run feature (which of
    sample/patient/compare to run). `run_reports` gates the report notebooks: their
    [notebook, files, staged_layout] tuples are emitted as `reports` and rendered by the
    caller through REPORT, which appends the single-cell sections when there is SC data.
    `report_samplesheet` (sample, alias, patient, timepoint, origin, file) is the user's
    samplesheet for bulk, and one synthesised by SC_REPORT_SAMPLESHEET for single-cell.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow BULKTCR_ANALYSIS {
    take:
    sample_map          // channel [meta, file]: per-unit table, canonical clonotype schema
    per_sample_stats    // channel [meta, file]: pre_filter_stats.csv per unit
    concat_cdr3         // path: pre-concatenated CDR3 table across units
    levels              // list, e.g. ['sample','patient','compare'] - which stages to run
    run_reports         // bool: render the report notebooks?
    convert_files       // channel: list of [meta, file] clonotype tables for the
                         //   discovery-brief report's VDJdb section
    report_samplesheet  // value channel: samplesheet the report notebooks read
    repertoire_clones   // value channel: clone table for REPERTOIRE_METRICS - single-cell
                        //   paired_clones.tsv, or NO_FILE for bulk (uses concat_cdr3_sorted)
    run_tcrpheno        // bool: run TCRPHENO (bulk and single-cell VDJ-only; not VDJ+GEX)

    main:
    ANNOTATE( sample_map, concat_cdr3 )

    def ch_sample_csv = channel.empty()
    def ch_tcrdist_clone_df = channel.empty()
    def ch_tcrdist_output = channel.empty()
    def ch_tcrdist_cluster_map = channel.empty()
    def ch_v_family = channel.empty()
    def ch_j_family = channel.empty()
    def ch_tcrdist_files = channel.value([])
    def ch_olga_files = channel.value([])
    def ch_vdjdb_files = channel.value([])
    def ch_convergence_files = channel.value([])
    def ch_tcrpheno_files = channel.value([])

    def ch_giana_clusters = channel.empty()
    def ch_gliph2_cluster_details = channel.empty()
    def ch_giana_files = channel.value([])
    def ch_gliph2_all_motifs = channel.value([])
    def ch_gliph2_clone_network = channel.value([])
    def ch_gliph2_cluster_member_details = channel.value([])
    def ch_gliph2_global_similarities = channel.value([])

    def ch_shared_cdr3 = channel.empty()
    def ch_selection_files = channel.empty()
    def ch_clonal_dynamics_files = channel.value([])
    def ch_compartment_tables = channel.value([])
    def ch_reference_tables = channel.value([])
    def ch_reports = channel.empty()
    def ch_sample_stats = channel.empty()
    def ch_repertoire_tables = channel.empty()

    if (levels.contains('sample')) {
        SAMPLE(
            ANNOTATE.out.processed_samples,
            per_sample_stats,
            ANNOTATE.out.cdr3_pgen,
            ANNOTATE.out.olga_stats,
            run_tcrpheno
        )

        ch_sample_csv = SAMPLE.out.sample_csv
        ch_v_family = SAMPLE.out.v_family
        ch_j_family = SAMPLE.out.j_family
        ch_olga_files = SAMPLE.out.olga_files
        ch_vdjdb_files = SAMPLE.out.vdjdb_files
        ch_convergence_files = SAMPLE.out.convergence_files
        ch_tcrpheno_files = SAMPLE.out.tcrpheno_files

        // Diversity, clone-size bins, overlap and sharing: computed once here and read by
        // every report notebook and the Master Summary.
        def metrics_clones = repertoire_clones
            .combine(ANNOTATE.out.concat_cdr3_sorted)
            .map { rc, concat -> rc.name == 'NO_FILE' ? concat : rc }
        REPERTOIRE_METRICS(
            SAMPLE.out.sample_csv.collectFile(name: "sample_calc_stats.csv", keepHeader: true, skip: 1, sort: true),
            metrics_clones,
            report_samplesheet
        )
        ch_sample_stats = REPERTOIRE_METRICS.out.sample_stats
        ch_repertoire_tables = REPERTOIRE_METRICS.out.tables
    }

    if (levels.contains('patient')) {
        PATIENT( ANNOTATE.out.processed_samples )

        ch_tcrdist_clone_df = PATIENT.out.tcrdist_patient_clones
        ch_tcrdist_output = PATIENT.out.tcrdist_patient_matrix
        ch_tcrdist_cluster_map = PATIENT.out.tcrdist_cluster_map
        ch_tcrdist_files = PATIENT.out.tcrdist_files
        ch_giana_clusters = PATIENT.out.giana_clusters
        ch_gliph2_cluster_details = PATIENT.out.gliph2_cluster_details
        ch_giana_files = PATIENT.out.giana_files
        ch_gliph2_all_motifs = PATIENT.out.gliph2_all_motifs
        ch_gliph2_clone_network = PATIENT.out.gliph2_clone_network
        ch_gliph2_cluster_member_details = PATIENT.out.gliph2_cluster_member_details
        ch_gliph2_global_similarities = PATIENT.out.gliph2_global_similarities
    }

    if (levels.contains('compare')) {
        COMPARE(
            ANNOTATE.out.concat_cdr3_sorted,
            ANNOTATE.out.cdr3_pgen,
            report_samplesheet,
            repertoire_clones
        )

        ch_shared_cdr3 = COMPARE.out.shared_cdr3
        ch_selection_files = COMPARE.out.selection_files
        ch_clonal_dynamics_files = COMPARE.out.clonal_dynamics_files
        ch_compartment_tables = COMPARE.out.compartment_tables
        ch_reference_tables = COMPARE.out.reference_tables
    }

    if (run_reports && levels.contains('sample')) {

        def sample_stats_agg = ch_sample_stats
        def overlap_tables = ch_repertoire_tables
            .map { fs -> fs.findAll { f -> f.name in ['overlap_samples.tsv', 'overlap_patients.tsv'] } }

        // input_format can now only be adaptive/airr (cellranger removed), so the
        // single-cell phenotype notebook branch is dead: always use the bulk notebook,
        // and there are never pseudobulk-phenotype files to stage.
        // Without TCRPHENO the discovery brief includes an empty stub instead.
        def pheno_notebook = run_tcrpheno ? file(params.template_pheno_bulk)
                                          : file("${file(params.template_qc).parent}/_tcrpheno_skipped.qmd")
        def pseudobulk_pheno_files = channel.value([])
        // Shared meta/timepoint-ranking setup, {{< include >}}'d by every report
        // notebook (and several of their nested templates) instead of each
        // carrying its own copy - stage it alongside every rendered notebook.
        def timepoint_order_partial = file("${file(params.template_qc).parent}/_timepoint_order.qmd")
        // Shared Master Summary look (style, interactive-figures note, plot theme) of the
        // QC, Discovery Brief and Details reports.
        def report_style_partial = file("${file(params.template_qc).parent}/_report_style.qmd")

        ch_qc_report = sample_stats_agg
            .combine(ANNOTATE.out.concat_cdr3_sorted)
            .combine(overlap_tables.map { l -> [l] })
            .map { sample_stats_csv, concat_cdr3_sorted, overlap_l ->
                tuple(
                    file(params.template_qc),
                    [sample_stats_csv,
                    concat_cdr3_sorted,
                    timepoint_order_partial,
                    report_style_partial] + overlap_l,
                    []
                )
            }
        ch_reports = ch_reports.mix(ch_qc_report)

        ch_details_sample_report = sample_stats_agg
            .combine(ANNOTATE.out.concat_cdr3_sorted)
            .combine(ch_v_family)
            .combine(ch_j_family)
            .combine(ch_olga_files.map { l -> [l] })
            .combine(ch_vdjdb_files.map { l -> [l] })
            .combine(ch_convergence_files.map { l -> [l] })
            .map { sample_stats_csv, concat_cdr3_sorted, v_family_file, j_family_file, olga_files_l, vdjdb_files_l, convergence_files_l ->
                def include_files = [file("${file(params.template_details_sample).parent}/template_sample.qmd"), timepoint_order_partial, report_style_partial]
                def report_files = [sample_stats_csv, concat_cdr3_sorted, v_family_file, j_family_file] +
                    olga_files_l + vdjdb_files_l + convergence_files_l + include_files
                def staged_layout = [
                    ["${projectName()}/sample/${sample_stats_csv.name}", sample_stats_csv.name],
                    ["${projectName()}/annotate/${concat_cdr3_sorted.name}", concat_cdr3_sorted.name],
                    ["${projectName()}/sample/${v_family_file.name}", v_family_file.name],
                    ["${projectName()}/sample/${j_family_file.name}", j_family_file.name]
                ] + olga_files_l.collect { f -> ["${projectName()}/olga/${f.name}", f.name] } +
                    vdjdb_files_l.collect { f -> ["${projectName()}/vdjdb/${f.name}", f.name] } +
                    convergence_files_l.collect { f -> ["${projectName()}/convergence/${f.name}", f.name] }
                tuple(
                    file(params.template_details_sample),
                    report_files,
                    staged_layout
                )
            }
        ch_reports = ch_reports.mix(ch_details_sample_report)

        if (levels.contains('compare')) {
            ch_discovery_report = sample_stats_agg
                .combine(ANNOTATE.out.concat_cdr3_sorted)
                .combine(ch_shared_cdr3)
                .combine(ch_tcrdist_files.map { l -> [l] })
                .combine(ch_vdjdb_files.map { l -> [l] })
                .combine(convert_files.map { l -> [l] })
                .combine(ch_tcrpheno_files.map { l -> [l] })
                .combine(pseudobulk_pheno_files.map { l -> [l] })
                .combine(ch_clonal_dynamics_files.map { l -> [l] })
                .combine(overlap_tables.map { l -> [l] })
                .map { sample_stats_csv, concat_cdr3_sorted, shared_cdr3_file, tcrdist_files_l, vdjdb_files_l, convert_files_l, tcrpheno_files_l, pseudobulk_files_l, clonal_dynamics_files_l, overlap_l ->
                    // convert_files_l is [meta, file] pairs, staged as ${meta.sample}_airr.tsv regardless of source basename.
                    def report_files = [sample_stats_csv, concat_cdr3_sorted, shared_cdr3_file, pheno_notebook, timepoint_order_partial, report_style_partial] +
                        tcrdist_files_l + vdjdb_files_l + convert_files_l.collect { _meta, f -> f } + tcrpheno_files_l + pseudobulk_files_l + clonal_dynamics_files_l + overlap_l
                    def staged_layout = [
                        ["${projectName()}/sample/${sample_stats_csv.name}", sample_stats_csv.name],
                        ["${projectName()}/annotate/${concat_cdr3_sorted.name}", concat_cdr3_sorted.name],
                        ["${projectName()}/tcrsharing/${shared_cdr3_file.name}", shared_cdr3_file.name],
                        ["template_pheno.qmd", pheno_notebook.name]
                    ] + tcrdist_files_l.collect { f -> ["${projectName()}/tcrdist3/${f.name}", f.name] } +
                        vdjdb_files_l.collect { f -> ["${projectName()}/vdjdb/${f.name}", f.name] } +
                        convert_files_l.collect { meta, f -> ["${projectName()}/convert/${meta.sample}_airr.tsv", f.name] } +
                        tcrpheno_files_l.collect { f -> ["${projectName()}/tcrpheno/${f.name}", f.name] } +
                        pseudobulk_files_l.collect { f -> ["${projectName()}/pseudobulk/${f.name}", f.name] } +
                        clonal_dynamics_files_l.collect { f -> ["${projectName()}/clonal_dynamics/${f.name}", f.name] } +
                        overlap_l.collect { f -> ["${projectName()}/repertoire/${f.name}", f.name] }
                    tuple(
                        file(params.template_discovery_brief),
                        report_files,
                        staged_layout
                    )
                }
            ch_reports = ch_reports.mix(ch_discovery_report)

            def details_notebooks_dir = file(params.template_details_compare).parent

            ch_details_compare_report = sample_stats_agg
                .combine(ANNOTATE.out.concat_cdr3_sorted)
                .combine(ch_shared_cdr3)
                .combine(ch_clonal_dynamics_files.map { l -> [l] })
                .map { sample_stats_csv, concat_cdr3_sorted, shared_cdr3_file, clonal_dynamics_files_l ->
                    def include_files = [
                        file("${details_notebooks_dir}/template_overlap.qmd"),
                        file("${details_notebooks_dir}/template_sharing.qmd"),
                        timepoint_order_partial,
                        report_style_partial
                    ]
                    tuple(
                        file(params.template_details_compare),
                        [sample_stats_csv, concat_cdr3_sorted, shared_cdr3_file] + clonal_dynamics_files_l + include_files,
                        [
                            ["${projectName()}/sample/${sample_stats_csv.name}", sample_stats_csv.name],
                            ["${projectName()}/annotate/${concat_cdr3_sorted.name}", concat_cdr3_sorted.name],
                            ["${projectName()}/tcrsharing/${shared_cdr3_file.name}", shared_cdr3_file.name]
                        ] + clonal_dynamics_files_l.collect { f -> ["${projectName()}/clonal_dynamics/${f.name}", f.name] }
                    )
                }
            ch_reports = ch_reports.mix(ch_details_compare_report)
        }

        // Patient-level details report (GIANA, TCRdist3, plus GLIPH2 when --use_gliph2). Rendered
        // when the patient stage ran (this block already requires run_reports && sample);
        // it does not additionally depend on the compare stage.
        if (levels.contains('patient')) {
            def patient_notebooks_dir = file(params.template_details_patient).parent
            def patient_include_files = [
                file("${patient_notebooks_dir}/template_giana.qmd"),
                file("${patient_notebooks_dir}/template_gliph.qmd"),
                timepoint_order_partial,
                report_style_partial
            ]

            ch_details_patient_report = sample_stats_agg
                .combine(ANNOTATE.out.concat_cdr3_sorted)
                .combine(ch_giana_files.map { l -> [l] })
                .combine(ch_tcrdist_files.map { l -> [l] })
                .combine(ch_gliph2_all_motifs.map { l -> [l] })
                .combine(ch_gliph2_clone_network.map { l -> [l] })
                .combine(ch_gliph2_cluster_member_details.map { l -> [l] })
                .combine(ch_gliph2_global_similarities.map { l -> [l] })
                .map { sample_stats_csv, concat_cdr3_sorted, giana_files_l, tcrdist_files_l,
                       all_motifs_pairs, clone_network_pairs, cluster_member_pairs, global_sim_pairs ->
                    def report_files = [sample_stats_csv, concat_cdr3_sorted] + giana_files_l + tcrdist_files_l +
                        all_motifs_pairs.collect { p -> p[1] } +
                        clone_network_pairs.collect { p -> p[1] } +
                        cluster_member_pairs.collect { p -> p[1] } +
                        global_sim_pairs.collect { p -> p[1] } +
                        patient_include_files
                    def staged_layout = [
                        ["${projectName()}/sample/${sample_stats_csv.name}", sample_stats_csv.name],
                        ["${projectName()}/annotate/${concat_cdr3_sorted.name}", concat_cdr3_sorted.name]
                    ] + giana_files_l.collect { f -> ["${projectName()}/giana/${f.name}", f.name] } +
                        tcrdist_files_l.collect { f -> ["${projectName()}/tcrdist3/${f.name}", f.name] } +
                        all_motifs_pairs.collect { p -> ["${projectName()}/gliph2/${p[0]}/${p[1].name}", p[1].name] } +
                        clone_network_pairs.collect { p -> ["${projectName()}/gliph2/${p[0]}/${p[1].name}", p[1].name] } +
                        cluster_member_pairs.collect { p -> ["${projectName()}/gliph2/${p[0]}/${p[1].name}", p[1].name] } +
                        global_sim_pairs.collect { p -> ["${projectName()}/gliph2/${p[0]}/${p[1].name}", p[1].name] }
                    tuple(
                        file(params.template_details_patient),
                        report_files,
                        staged_layout
                    )
                }
            ch_reports = ch_reports.mix(ch_details_patient_report)
        }
    }

    emit:
    processed_samples  = ANNOTATE.out.processed_samples
    concat_cdr3_sorted = ANNOTATE.out.concat_cdr3_sorted
    cdr3_pgen          = ANNOTATE.out.cdr3_pgen
    olga_stats         = ANNOTATE.out.olga_stats

    sample_csv        = ch_sample_csv
    sample_stats      = ch_sample_stats        // sample_stats.csv with diversity merged in
    repertoire_tables = ch_repertoire_tables   // REPERTOIRE_METRICS *.tsv
    tcrdist_clone_df  = ch_tcrdist_clone_df    // <patient>_tcrdist_patient_clones.csv
    tcrdist_output    = ch_tcrdist_output      // [patient, <patient>_tcrdist_patient_matrix.*]
    tcrdist_cluster_map = ch_tcrdist_cluster_map // <patient>_tcrdist_cluster_map.tsv
    v_family          = ch_v_family
    j_family          = ch_j_family
    tcrdist_files     = ch_tcrdist_files
    olga_files        = ch_olga_files
    vdjdb_files       = ch_vdjdb_files
    convergence_files = ch_convergence_files
    tcrpheno_files    = ch_tcrpheno_files

    giana_clusters                = ch_giana_clusters
    gliph2_cluster_details        = ch_gliph2_cluster_details
    giana_files                   = ch_giana_files
    gliph2_all_motifs             = ch_gliph2_all_motifs
    gliph2_clone_network          = ch_gliph2_clone_network
    gliph2_cluster_member_details = ch_gliph2_cluster_member_details
    gliph2_global_similarities    = ch_gliph2_global_similarities

    shared_cdr3 = ch_shared_cdr3
    selection_files = ch_selection_files
    clonal_dynamics_files = ch_clonal_dynamics_files
    compartment_tables = ch_compartment_tables   // COMPARTMENT_OVERLAP tables ([] without compare)
    reference_tables   = ch_reference_tables     // REFERENCE_MATCH tables ([] without a reference)

    reports = ch_reports
}
