/*
 * Bridge: MERGE_CELL_EXPORTS
 *
 * VDJ+GEX route: stacks TCELL_INTEGRATION's per-cell export (cells with GEX) and
 * VDJ_TO_BULK's vdj_cells_export.tsv (cells of libraries without GEX), so the cluster
 * mapping and consensus cover every library. Cell-state analyses do not read this table.
 */
process MERGE_CELL_EXPORTS {
    tag "Merge GEX + VDJ-only cells"
    label 'process_low'
    container "${params.container}"

    publishDir "${params.outdir}/bridge/merge_cell_exports", mode: 'copy', overwrite: true

    input:
    path gex_export, stageAs: 'gex_export_cells.tsv'
    path vdj_export, stageAs: 'vdj_cells_export.tsv'   // NO_FILE when absent

    output:
    path "cluster_export_cells.tsv", emit: export_cells

    script:
    def vdj = (vdj_export.size() > 0) ? "vdj_cells_export.tsv" : ""
    """
    merge_cell_exports.py gex_export_cells.tsv ${vdj} --out cluster_export_cells.tsv
    """

    stub:
    """
    cp gex_export_cells.tsv cluster_export_cells.tsv
    """
}
