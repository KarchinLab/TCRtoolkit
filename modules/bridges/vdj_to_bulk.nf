/*
 * Bridge 3: VDJ_TO_BULK
 *
 * Converts VDJ_QC's contigs_after_qc.tsv (per-contig rows, one per chain per cell)
 * into per-sample AIRR-format TSVs for TCRtoolkit.
 *
 * VDJ-only route: every library. VDJ+GEX route: only the libraries with no cells in the
 * GEX object (exclude_samples is the GEX export; its libraries are pseudobulked from their
 * integrated cells by SC_TO_CDR3), so they still get every TCR-only analysis. Then it also
 * writes their per-cell rows (vdj_cells_export.tsv) for the cluster mapping / consensus.
 */

process VDJ_TO_BULK {
    tag "VDJ → Bulk (Bridge 3)"
    label 'process_low'
    container "${params.container}"

    publishDir "${params.outdir}/bridge/vdj_to_bulk", mode: 'copy', overwrite: true

    input:
    path  contigs_after_qc
    val   sample_col
    path  sample_sheet
    // GEX export, or NO_FILE (VDJ-only route). Renamed so it never collides with a
    // NO_FILE sample sheet.
    path  exclude_samples, stageAs: 'gex_samples.tsv'

    output:
    // Optional: empty when every library has GEX.
    path "bulk_samples/*.tsv",        emit: bulk_tsv_files, optional: true
    path "synthetic_samplesheet.csv", emit: samplesheet
    path "paired_clones.tsv",         emit: paired_clones
    path "vdj_cells_export.tsv",      emit: cells_export, optional: true
    path "pseudobulk_cells.tsv",      emit: cells_tracking

    script:
    def ss = (sample_sheet && sample_sheet.name != 'NO_FILE') ? "--sample-sheet ${sample_sheet}" : ""
    def ex = (exclude_samples.size() > 0) ? "--exclude-samples ${exclude_samples} --cells-export" : ""
    """
    vdj_to_bulk.py \\
        "${contigs_after_qc}" \\
        "${sample_col}" ${ss} ${ex}
    """
}
