process MASTER_SUMMARY {
    tag "${project_name}"
    label 'process_medium'
    container "${params.container}"

    // Published with the report notebooks (report/<name>/), as report/master_summary/.
    publishDir "${params.outdir}/report/master_summary", mode: 'copy', overwrite: true

    input:
      // Core per-cell inputs. stageAs with a real extension matters: the .qmd picks its
      // reader from the extension, and knitr/quarto infer image type the same way.
      // Marker-panel expression per state and clone group (SC_MARKER_EXPRESSION), in place
      // of the Seurat object: rendering never loads the expression matrix. NO_FILE off the
      // GEX route.
      path marker_table,      stageAs: 'intables/markers/marker_expression.tsv'
      path export_cells,      stageAs: 'in_export_cells.tsv'

      // Each upstream module contributes its whole tables/ directory under
      // intables/<module>/: a module that did not run on this route simply stages nothing,
      // the .qmd finds no files, and the affected sections render an explanatory note. Only
      // the modules behind the sections still rendered here (consensus clustering and the
      // GEX section); the run-level QC, repertoire and clustering tables go to the report
      // notebooks through REPORT_BUNDLE.
      // The run-level steps of the pipeline walkthrough (VDJ QC -> pseudobulk gate ->
      // per-sample -> repertoire -> comparison). Same directories REPORT_BUNDLE gives the
      // notebooks; the walkthrough quotes each step's headline numbers and points at the
      // report that holds it in full.
      path vdj_qc_tables,     stageAs: 'intables/vdj_qc/*'
      path pseudobulk_tables, stageAs: 'intables/pseudobulk/*'
      path sample_tables,     stageAs: 'intables/sample/*'
      path compare_tables,    stageAs: 'intables/compare/*'
      path repertoire_tables, stageAs: 'intables/repertoire/*'

      path rollup_tables,     stageAs: 'intables/rollup/*'
      path tcell_tables,      stageAs: 'intables/tcell/*'
      path conga_tables,      stageAs: 'intables/conga/*'
      path consensus_tables,  stageAs: 'intables/consensus/*'
      path tcri_tables,       stageAs: 'intables/tcri/*'
      path clonal_tables,     stageAs: 'intables/clonal/*'
      // COMPARTMENT_OVERLAP (compartment flow section) and REFERENCE_MATCH (cross-study
      // section); empty lists when compare did not run / the reference comparison is off.
      path compartment_tables, stageAs: 'intables/compartment/*'
      path reference_tables,   stageAs: 'intables/reference/*'

      // The Discovery Brief flattened to markdown by RENDER_NOTEBOOK
      // (bin/notebook_to_markdown.py), or NO_FILE without the report notebooks.
      path discovery_md,      stageAs: 'in_discovery_brief.md'

      // Master_Summary_Report.qmd plus its partials (_ms_setup, _sc_gex, _sc_gex_stub) and
      // the standalone SC_GEX_Report.qmd wrapper.
      path qmd_files,         stageAs: 'src/*'
      val  barrier_done
      val  project_name

    output:
      path "Master_Summary_Report.html", emit: report_html
      path "Master_Summary_Report/tables/*",  emit: tables,  optional: true
      path "Master_Summary_Report/figures/*", emit: figures, optional: true
      // GEX route only: the single-cell GEX section rendered on its own.
      path "SC_GEX_Report.html",              emit: gex_html, optional: true
      path "SC_GEX_Report/tables/*",          emit: gex_tables, optional: true
      path "SC_GEX_Report/figures/*",         emit: gex_figures, optional: true

    script:
    """
    # Bulk cohorts embed large figures; the flattened Discovery Brief alone can pass 90 MB, too large for the default JavaScript heap.
    export QUARTO_DENO_EXTRA_OPTIONS=--v8-flags=--max-old-space-size=${params.quarto_heap_mb}
    mkdir -p Master_Summary_Report/tables Master_Summary_Report/figures
    cp -L src/*.qmd .

    # No clonal dynamics tables (no patient has two timepoints): leave out the sections
    # between the dynamics markers.
    if [ ! -s intables/clonal/clonotypes.csv ]; then
      sed -i '/<!-- dynamics:start -->/,/<!-- dynamics:end -->/d' *.qmd
    fi

    # The GEX section is a static include: the T-cell integration export only exists when a
    # GEX object was supplied, so without it the stub stands in under the partial's name.
    gex=false
    if [ -s intables/tcell/tcr_export_cells_with_embedding.tsv ]; then gex=true; else cp _sc_gex_stub.qmd _sc_gex.qmd; fi

    # The Discovery Brief, split into one file per section so the walkthrough can place each
    # under the step that produced it (bin/split_brief.py always writes every _brief_*.md, so
    # the walkthrough's includes resolve either way). Without the report notebooks there is no
    # Brief: the files are empty and one note says why.
    if [ -s in_discovery_brief.md ]; then
      split_brief.py in_discovery_brief.md .
    else
      for f in intro clonality overlap persistence dynamics tcrdist vdjdb publicity phenotype other; do
        : > _brief_\$f.md
      done
      printf '%s\\n' '::: {.callout-note appearance="simple"}' \
        'The repertoire findings (clonality, overlap, clonal dynamics, TCRdist3 networks, VDJdb and publicity) come from the report notebooks, which did not run (`--run_reports false`).' \
        ':::' > _brief_intro.md
    fi

    # R's etc/Renviron rewrites PATH at startup, so the report cannot find this on its own.
    export TCRTK_FIGURES_R="\$(command -v tcrtk_figures.R || true)"
    common=(
      -P project_name="${project_name}"
      -P modality="${(params.mode ?: 'bulk').toLowerCase()}"
      -P tables_dir="intables"
      -P export_cells_file="${export_cells}"
      -P label_col="${params.label_col}"
      -P sample_col="${params.sample_col}"
      -P patient_col="${params.patient_col}"
      -P condition_col="${params.condition_col}"
      -P timepoint_col="${params.timepoint_col}"
      -P timepoint_order="${params.timepoint_order ?: ''}"
      -P cohort_time_col="${params.cohort_time_col ?: ''}"
      -P compartment_top_n=${params.compartment_top_n}
      -P tcrdist_radius=${params.tcrdist_radius}
      -P write_figure_tables=${params.write_figure_tables ? 'true' : 'false'}
    )

    quarto render Master_Summary_Report.qmd "\${common[@]}" -P outdir="Master_Summary_Report"

    if [ "\$gex" = true ]; then
      mkdir -p SC_GEX_Report/tables SC_GEX_Report/figures
      quarto render SC_GEX_Report.qmd "\${common[@]}" -P outdir="SC_GEX_Report"
    fi

    # SVG + PNG copies of the saved interactive figures (skipped without kaleido).
    # The script now leaves a _static_export.log beside the figures either way: this runs
    # with `|| true`, and the Master Summary shipped seven .json figures with no SVG/PNG
    # and nothing in the published results to say why.
    tcrtk_export_figures.py Master_Summary_Report/figures/report SC_GEX_Report/figures/report || true

    if [ "${params.write_figure_tables ? 'true' : 'false'}" = "true" ]; then
      tcrtk_figure_tables.py Master_Summary_Report/figures/report SC_GEX_Report/figures/report || true
    fi
    """
}
