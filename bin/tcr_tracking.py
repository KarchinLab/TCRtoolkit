#!/usr/bin/env python3
"""
TCR_TRACKING: one row per sample following its TCRs from the input to the analysed
clonotype table, built from the counts the steps already write. Nothing is recomputed.

Single-cell (contigs -> cells -> clonotypes):
    vdj_input_contigs / vdj_input_cells     VDJ_QC, before any filter
    vdj_qc_contigs    / vdj_qc_cells        VDJ_QC, after every filter
    vdj_qc_main_filter                      the filter that removed the most cells
    pseudobulk_source                       gex: cells of the GEX object (TCELL_INTEGRATION);
                                            vdj: library without GEX, pseudobulked from contigs
    cells_not_in_gex                        QC-passing cells with no GEX barcode partner
    cells_with_tcr                          cells entering the beta-chain pseudobulk
    cells_no_trb                            of those, cells without a beta chain (alpha only)
    cells_trb / clones_trb                  cells and TRB clonotypes in the pseudobulk table
    gate_units / gate_units_pass            pseudobulk QC gate (units = sample, or sample x
                                            phenotype with --pseudobulk_by_phenotype)
    removed_at / removal_reason             stage and reason a sample left the analyses
                                            (pseudobulk QC gate, or the sample information
                                            check after it); empty = analysed
    cells_analysed / clones_analysed        what the downstream analyses see
    pct_cells_analysed                      cells_analysed / vdj_input_cells
    largest_loss_step                       the step that lost the most cells

Bulk (clonotype rows and molecules -> analysed clonotypes):
    input_clones, nonproductive_clones, missing_junction_clones, analysed_clones,
    pct_clones_analysed, input_count, analysed_count, pct_count_analysed
    (count = duplicate_count: templates, UMIs or reads, as the input reports them)

Inputs are found by name in --indir (all optional; the table holds what is present):
    qc_filter_attrition.tsv, vdj_qc_summary_before_after.tsv   (VDJ_QC)
    pseudobulk_cells.tsv                                       (SC_TO_CDR3 / VDJ_TO_BULK)
    pseudobulk_qc_summary.csv, sample_inclusion_summary.csv    (PSEUDOBULK_QC)
    pre_filter_stats.csv                                       (ANNOTATE_PROCESS, bulk)

Outputs: tcr_tracking.tsv (+ vdj_qc_filter_attrition.tsv on single-cell runs).
"""

import argparse
import os

import pandas as pd

META_COLS = ['patient', 'patient_id', 'origin', 'timepoint']

# Output column order: the steps in the order a TCR passes them.
ORDER = ['vdj_input_contigs', 'vdj_input_cells', 'vdj_qc_contigs', 'vdj_qc_cells',
         'vdj_qc_main_filter', 'pseudobulk_source', 'cells_not_in_gex', 'cells_with_tcr',
         'cells_no_trb', 'cells_trb', 'clones_trb', 'gate_units', 'gate_units_pass',
         'removed_at', 'removal_reason',
         'cells_analysed', 'clones_analysed', 'pct_cells_analysed', 'largest_loss_step',
         'input_clones', 'nonproductive_clones', 'missing_junction_clones', 'analysed_clones',
         'pct_clones_analysed', 'input_count', 'analysed_count', 'pct_count_analysed']


def read(indir, name):
    path = os.path.join(indir, name)
    if not os.path.isfile(path) or os.path.getsize(path) == 0:
        return None
    df = pd.read_csv(path, sep=',' if name.endswith('.csv') else '\t', low_memory=False)
    return df if len(df) else None


def pct(num, den):
    num = pd.to_numeric(num, errors='coerce')
    den = pd.to_numeric(den, errors='coerce')
    return (100 * num / den.where(den > 0)).round(2)


def vdj_qc_counts(indir):
    """Per sample: contigs / cells before and after VDJ QC, and the filter that cost most cells."""
    att = read(indir, 'qc_filter_attrition.tsv')
    if att is not None:
        att = att.sort_values(['sample', 'step_order'])
        g = att.groupby('sample', sort=False)
        out = pd.DataFrame({
            'vdj_input_contigs': g['contigs'].first(),
            'vdj_input_cells':   g['cells'].first(),
            'vdj_qc_contigs':    g['contigs'].last(),
            'vdj_qc_cells':      g['cells'].last(),
        })
        lost = att[att['cells_removed'] > 0]
        if len(lost):
            top = lost.loc[lost.groupby('sample')['cells_removed'].idxmax(), ['sample', 'step']]
            out['vdj_qc_main_filter'] = top.set_index('sample')['step']
        else:
            out['vdj_qc_main_filter'] = pd.NA
        return out.reset_index(), att
    summ = read(indir, 'vdj_qc_summary_before_after.tsv')
    if summ is None:
        return None, None
    ren = {'contigs_before': 'vdj_input_contigs', 'cells_with_any_before': 'vdj_input_cells',
           'contigs_after': 'vdj_qc_contigs', 'cells_with_any_after': 'vdj_qc_cells'}
    summ = summ.rename(columns=ren)
    return summ[['sample'] + [c for c in ren.values() if c in summ.columns]], None


def single_cell(indir):
    vdj, att = vdj_qc_counts(indir)
    pb = read(indir, 'pseudobulk_cells.tsv')
    gate = read(indir, 'pseudobulk_qc_summary.csv')
    incl = read(indir, 'sample_inclusion_summary.csv')
    if vdj is None and pb is None:
        return None, None

    out = vdj if vdj is not None else pd.DataFrame(columns=['sample'])
    out['sample'] = out['sample'].astype(str)

    if pb is not None:
        pb['sample'] = pb['sample'].astype(str)
        pb['unit'] = pb['unit'].astype(str)
        per = (pb.groupby('sample')
                 .agg(pseudobulk_source=('source', 'first'), cells_with_tcr=('n_cells_tcr', 'sum'),
                      cells_no_trb=('n_cells_no_trb', 'sum'), cells_trb=('n_cells_trb', 'sum'),
                      clones_trb=('n_clones_trb', 'sum'))
                 .reset_index())
        out = out.merge(per, on='sample', how='outer')
        unit_sample = dict(zip(pb['unit'], pb['sample']))
    else:
        unit_sample = {}

    if gate is not None:
        gate['unit'] = gate['sample'].astype(str)
        gate['sample'] = gate['unit'].map(unit_sample).fillna(gate['unit'])
        gate['passed'] = gate['pass'].astype(str).str.upper().isin(['PASS', 'TRUE'])
        # Units removed by the sample information check passed the gate but are not analysed.
        removed = set()
        if incl is not None:
            incl['sample'] = incl['sample'].astype(str)
            removed = set(incl.loc[incl['status'] == 'REMOVED', 'sample'])
        gate['analysed'] = gate['passed'] & ~gate['unit'].isin(removed)
        g = (gate.assign(c_gate=gate['n_cells'].where(gate['passed'], 0),
                         c_pass=gate['n_cells'].where(gate['analysed'], 0),
                         k_pass=gate['n_clones'].where(gate['analysed'], 0))
                 .groupby('sample')
                 .agg(gate_units=('unit', 'size'), gate_units_pass=('passed', 'sum'),
                      cells_gate_pass=('c_gate', 'sum'),
                      cells_analysed=('c_pass', 'sum'), clones_analysed=('k_pass', 'sum'))
                 .reset_index())
        out = out.merge(g, on='sample', how='outer')
        # A sample with no pseudobulk unit at all never reached the gate.
        for c in ('gate_units', 'gate_units_pass', 'cells_gate_pass', 'cells_analysed', 'clones_analysed'):
            out[c] = out[c].fillna(0).astype(int)
        if incl is not None:
            rm = incl[incl['status'] == 'REMOVED'].copy()
            rm['sample'] = rm['sample'].map(unit_sample).fillna(rm['sample'])
            j = lambda v: '; '.join(dict.fromkeys(x for x in v.astype(str) if x and x != 'nan'))
            r = (rm.groupby('sample').agg(removed_at=('removed_at', j), removal_reason=('reason', j))
                   .reset_index())
            out = out.merge(r, on='sample', how='left')

    if {'vdj_qc_cells', 'cells_with_tcr', 'pseudobulk_source'} <= set(out.columns):
        # Only GEX-route libraries lose cells at the barcode match.
        gex = out['pseudobulk_source'] == 'gex'
        out['cells_not_in_gex'] = (out['vdj_qc_cells'] - out['cells_with_tcr']).where(gex, 0).clip(lower=0)
    if 'vdj_input_cells' in out.columns and 'cells_analysed' in out.columns:
        out['pct_cells_analysed'] = pct(out['cells_analysed'], out['vdj_input_cells'])

    # The step that lost the most cells (ties: the earliest).
    steps = [('vdj_qc', 'vdj_input_cells', 'vdj_qc_cells'),
             ('gex_match', None, 'cells_not_in_gex'),
             ('no_trb_chain', None, 'cells_no_trb'),
             ('pseudobulk_gate', 'cells_trb', 'cells_gate_pass'),
             ('sample_info_check', 'cells_gate_pass', 'cells_analysed')]
    losses = {}
    for name, a, b in steps:
        if b not in out.columns or (a is not None and a not in out.columns):
            continue
        losses[name] = (out[a] - out[b]) if a else out[b]
    if losses:
        L = pd.DataFrame(losses).apply(pd.to_numeric, errors='coerce').fillna(0)
        out['largest_loss_step'] = L.idxmax(axis=1).where(L.max(axis=1) > 0, 'none')
    out = out.drop(columns=['cells_gate_pass'], errors='ignore')
    return out, att


def bulk(indir):
    st = read(indir, 'pre_filter_stats.csv')
    if st is None:
        return None
    out = pd.DataFrame({'sample': st['sample'].astype(str), 'input_clones': st['total_clones'],
                        'nonproductive_clones': st['nonproductive_clones']})
    for c in ('missing_junction_clones', 'analysed_clones'):
        out[c] = st[c] if c in st.columns else pd.NA
    if 'analysed_clones' in st.columns:
        out['pct_clones_analysed'] = pct(st['analysed_clones'], st['total_clones'])
    if {'total_count', 'analysed_count'} <= set(st.columns):
        out['input_count'] = st['total_count']
        out['analysed_count'] = st['analysed_count']
        out['pct_count_analysed'] = pct(st['analysed_count'], st['total_count'])
    return out


def add_meta(out, samplesheet):
    if not samplesheet or not os.path.isfile(samplesheet) or os.path.getsize(samplesheet) == 0:
        return out
    try:
        ss = pd.read_csv(samplesheet, sep=None, engine='python', dtype=str)
    except Exception:
        return out
    if 'sample' not in ss.columns:
        return out
    keep = ['sample'] + [c for c in META_COLS if c in ss.columns]
    ss = ss[keep].drop_duplicates('sample')
    # Samples of the samplesheet that produced nothing at all still get a row.
    return ss.merge(out, on='sample', how='outer')


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[1])
    ap.add_argument('--indir', required=True)
    ap.add_argument('--mode', choices=['bulk', 'singlecell'], required=True)
    ap.add_argument('--samplesheet', default=None)
    ap.add_argument('--outdir', default='.')
    a = ap.parse_args()

    os.makedirs(a.outdir, exist_ok=True)
    att = None
    if a.mode == 'bulk':
        out = bulk(a.indir)
    else:
        out, att = single_cell(a.indir)
    if out is None:
        out = pd.DataFrame(columns=['sample'])
    out = add_meta(out, a.samplesheet).sort_values('sample')
    lead = ['sample'] + [c for c in META_COLS if c in out.columns]
    out = out[lead + [c for c in ORDER if c in out.columns]
              + [c for c in out.columns if c not in lead and c not in ORDER]]
    # Counts stay integers when a samplesheet-only sample brings empty cells.
    for c in out.columns:
        if c not in lead and not c.startswith('pct_') and pd.api.types.is_float_dtype(out[c]):
            v = out[c].dropna()
            if len(v) == 0 or (v == v.round()).all():
                out[c] = out[c].round().astype('Int64')
    out.to_csv(os.path.join(a.outdir, 'tcr_tracking.tsv'), sep='\t', index=False)
    if att is not None:
        att.to_csv(os.path.join(a.outdir, 'vdj_qc_filter_attrition.tsv'), sep='\t', index=False)
    print(f"[TCR_TRACKING] {len(out)} sample(s) -> tcr_tracking.tsv")


if __name__ == '__main__':
    main()
