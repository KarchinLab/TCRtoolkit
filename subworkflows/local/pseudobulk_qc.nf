#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

include {
    PSEUDOBULK_QC_CALC
    PSEUDOBULK_QC_AGGREGATE as PSEUDOBULK_QC_SUMMARY
    PSEUDOBULK_QC_AGGREGATE as PSEUDOBULK_VFAMILY_SUMMARY
    SAMPLE_INCLUSION
} from '../../modules/local/pseudobulk_qc/main'

// Values the sample sheet leaves blank (pandas writes NaN as "", but hand-edited sheets vary).
def isBlank(v) {
    def t = v == null ? '' : v.toString().trim()
    return t == '' || t.toLowerCase() in ['nan', 'na', 'none', 'null']
}

def cellValue(row, col) {
    return isBlank(row[col]) ? '' : row[col].toString().trim()
}

// Per sample-sheet sample: its patient and timepoint (for the inclusion report) and the
// columns it leaves blank among those the patient / timepoint analyses need
// (params.patient_col, params.timepoint_col), as [sample: [patient:, timepoint:, missing: []]].
// A column is only required when the sheet has it AND at least one sample fills it: a cohort
// with no timepoints at all is not longitudinal, and its samples are all kept (clonal
// dynamics is skipped instead). With --drop_missing_metadata false nothing is missing.
def sampleSheetInfo() {
    def info = [:]
    if (!params.sample_sheet) return info
    def ss = file(params.sample_sheet)
    if (!ss.exists()) return info
    def first = ss.readLines().find { l -> l.trim() }
    if (!first) return info
    def rows = ss.splitCsv(header: true, sep: first.contains('\t') ? '\t' : ',')
    if (!rows) return info
    def sampleCol = params.vdj_meta_sample_col ?: 'sample'
    def patientCol = params.patient_col ?: 'patient_id'
    def timeCol = params.timepoint_col ?: 'timepoint'
    def header = rows[0].keySet()
    def check = params.drop_missing_metadata?.toString()?.toLowerCase() != 'false'
    def required = !check ? [] : [patientCol, timeCol]
        .findAll { c -> c in header && rows.any { r -> !isBlank(r[c]) } }
    rows.each { r ->
        def s = r[sampleCol]?.toString()?.trim()
        if (!s) return
        info[s] = [patient: cellValue(r, patientCol), timepoint: cellValue(r, timeCol),
                   missing: required.findAll { c -> isBlank(r[c]) }]
    }
    return info
}

// A unit's sample-sheet sample: the unit name minus a "__<phenotype>" suffix.
def baseSample(meta) {
    def unit = meta.sample.toString()
    def phen = (meta.phenotype ?: '').toString()
    return (phen && unit.endsWith("__${phen}")) ? unit[0..<(unit.length() - phen.length() - 2)] : unit
}

/*
 * PSEUDOBULK_QC_SW
 *
 * TCRtoolkit QC gate applied to pseudobulk-derived bulk TCR data
 * (SC_TO_BULK in combined Track B, SC_TO_CDR3 in full-SC mode).
 *
 * For every sample it computes n_clones / n_cells and gates on:
 *     n_clones >= params.pseudobulk_qc_min_clones  AND
 *     n_cells  >= params.pseudobulk_qc_min_cells
 *
 * Behaviour on failing samples (params.pseudobulk_qc_mode):
 *     'drop'      (default) — skip failing samples, continue with survivors
 *     'hard_stop'           — abort the run if any sample fails QC
 *
 * Sample information check (after the gate, so every sample is QC'd first):
 *     a QC-passing unit whose sample-sheet row leaves params.patient_col or
 *     params.timepoint_col blank is REMOVED from all downstream analysis - the patient
 *     pooling and the timepoint reports cannot place it. See sampleSheetInfo().
 *     Disable with --drop_missing_metadata false.
 *
 * Emits:
 *     sample_map  — [meta, file] for units passing QC AND the sample information check
 *     concat_cdr3 — concatenated CDR3 file rebuilt from passing samples
 *                   (consumed by ANNOTATE in full-SC mode)
 *     qc_summary  — per-sample QC table (includes dropped samples)
 *     v_family    — per-sample V gene-family usage table
 */
workflow PSEUDOBULK_QC_SW {
    take:
    sample_map   // channel: [meta, file] pseudobulk per-sample TCR tables

    main:
    def min_clones = params.pseudobulk_qc_min_clones
    def min_cells  = params.pseudobulk_qc_min_cells
    def gate_mode  = (params.pseudobulk_qc_mode ?: 'drop').toLowerCase()

    // Wrap the scalar thresholds as explicit value channels. Nextflow 24.10 does not
    // reliably auto-broadcast a bare value passed alongside a queue-channel input.
    PSEUDOBULK_QC_CALC( sample_map, channel.value(min_clones), channel.value(min_cells) )

    branched = PSEUDOBULK_QC_CALC.out.scored.branch { _meta, _file, qc_pass, _nc, _ce ->
        pass: qc_pass == 'PASS'
        fail: true
    }

    // Log every dropped sample
    branched.fail.view { meta, _file, _qc_pass, nc, ce ->
        "[Pseudobulk QC] DROPPED '${meta.sample}': clones=${nc} (min ${min_clones}), cells=${ce} (min ${min_cells})"
    }

    // Optional hard-stop: abort the run if any sample fails QC
    if (gate_mode == 'hard_stop') {
        branched.fail
            .map { meta, _file, _qc_pass, nc, ce -> "${meta.sample} (clones=${nc}, cells=${ce})" }
            .collect()
            .subscribe { failed ->
                if (failed) {
                    throw new RuntimeException(
                        "[Pseudobulk QC] hard-stop: ${failed.size()} sample(s) failed QC -> ${failed.join('; ')}"
                    )
                }
            }
    }

    // ── Sample information check, on QC-passing units ─────────────────────
    def info = sampleSheetInfo()
    def gaps = info.findAll { _s, v -> v.missing }.collectEntries { s, v -> [s, v.missing] }
    checked = branched.pass.branch { meta, _file, _qc_pass, _nc, _ce ->
        removed: gaps.containsKey(baseSample(meta))
        keep: true
    }
    checked.removed.view { meta, _file, _qc_pass, _nc, _ce ->
        "[Sample info] REMOVED '${meta.sample}' after pseudobulk QC: " +
        "${gaps[baseSample(meta)].join(' and ')} blank in the sample sheet"
    }

    // Units passing both -> [meta, file]
    passed_map = checked.keep.map { meta, file, _qc_pass, _nc, _ce -> [meta, file] }

    // Warn (drop mode) if nothing survived the gate
    passed_map.count().subscribe { n ->
        if (n == 0) {
            log.warn "[Pseudobulk QC] No samples passed QC " +
                     "(min_clones=${min_clones}, min_cells=${min_cells}); downstream steps will be skipped."
        }
    }

    // Rebuild concatenated CDR3 from passing samples (for ANNOTATE)
    concat_cdr3 = passed_map
        .map { _meta, file -> file }
        .collectFile(name: 'concat_cdr3.tsv', keepHeader: true, skip: 1)

    // ── Reporting (non-redundant): QC summary + V gene-family usage ──────────
    PSEUDOBULK_QC_SUMMARY( PSEUDOBULK_QC_CALC.out.qc_csv.collect(), 'pseudobulk_qc_summary.csv' )
    PSEUDOBULK_VFAMILY_SUMMARY( PSEUDOBULK_QC_CALC.out.v_family_csv.collect(), 'pseudobulk_v_family.csv' )

    // Which units reached the analyses, and where / why the others were removed.
    metadata_check = PSEUDOBULK_QC_CALC.out.scored
        .map { meta, _file, _qc_pass, _nc, _ce ->
            def i = info[baseSample(meta)] ?: [patient: '', timepoint: '', missing: []]
            [meta.sample, i.missing.join(';'), i.patient, i.timepoint].join('\t')
        }
        .collectFile(name: 'metadata_check.tsv', newLine: true, sort: true,
                     seed: ['sample', 'missing', 'patient', 'timepoint'].join('\t'))
    SAMPLE_INCLUSION( PSEUDOBULK_QC_SUMMARY.out.aggregated_csv, metadata_check )

    emit:
    sample_map  = passed_map
    concat_cdr3 = concat_cdr3
    qc_summary  = PSEUDOBULK_QC_SUMMARY.out.aggregated_csv
    v_family    = PSEUDOBULK_VFAMILY_SUMMARY.out.aggregated_csv
    inclusion   = SAMPLE_INCLUSION.out.summary
}
