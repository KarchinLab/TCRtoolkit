#!/usr/bin/env python3
"""
Sample inclusion: one row per pseudobulk unit saying whether it reached the analyses and,
if not, at which stage it was removed and why.

Stages, in the order a sample passes them:
  1. Pseudobulk QC gate       too few clones / cells   (PSEUDOBULK_QC_CALC)
  2. Sample information check  patient / timepoint blank in the sample sheet; applied to
                               units that PASSED the QC gate, so they are QC'd first

Usage:
    sample_inclusion.py <pseudobulk_qc_summary.csv> <metadata_check.tsv> <out.csv>

metadata_check.tsv: sample<TAB>missing[<TAB>patient<TAB>timepoint], where missing is a
';'-separated list of the sample sheet columns left blank for that unit (empty = complete);
patient / timepoint are the unit's sample-sheet values, carried into the table for the report.
"""

import sys

import pandas as pd

STAGE_QC = 'Pseudobulk QC gate (after VDJ QC)'
STAGE_META = 'Sample information check (after pseudobulk QC)'


def main():
    qc_path, check_path, out_path = sys.argv[1:4]
    qc = pd.read_csv(qc_path)
    qc['sample'] = qc['sample'].astype(str)
    chk = pd.read_csv(check_path, sep='\t', dtype=str, keep_default_na=False)
    chk['sample'] = chk['sample'].astype(str)
    for c in ('missing', 'patient', 'timepoint'):
        if c not in chk.columns:
            chk[c] = ''
    chk = chk.drop_duplicates('sample').set_index('sample')
    missing = chk['missing'].to_dict()

    rows = []
    for r in qc.to_dict('records'):
        gaps = [g for g in str(missing.get(r['sample'], '')).split(';') if g]
        qc_pass = str(r['pass']).upper() in ('PASS', 'TRUE')
        if not qc_pass:
            why = []
            if r['n_clones'] < r['min_clones']:
                why.append(f"{r['n_clones']} clones (minimum {r['min_clones']})")
            if r['n_cells'] < r['min_cells']:
                why.append(f"{r['n_cells']} cells (minimum {r['min_cells']})")
            reason = 'Too few TCRs: ' + ', '.join(why)
            if gaps:
                reason += f"; also missing {' and '.join(gaps)} in the sample sheet"
            status, stage = 'REMOVED', STAGE_QC
        elif gaps:
            status, stage = 'REMOVED', STAGE_META
            reason = (f"Missing {' and '.join(gaps)} in the sample sheet: passed QC, but cannot be "
                      "placed in the patient / timepoint analyses")
        else:
            status, stage, reason = 'INCLUDED', '', ''
        rows.append({'sample': r['sample'], 'status': status, 'removed_at': stage, 'reason': reason,
                     'patient': chk['patient'].get(r['sample'], ''),
                     'timepoint': chk['timepoint'].get(r['sample'], ''),
                     'n_clones': r['n_clones'], 'n_cells': r['n_cells'],
                     'pseudobulk_qc': 'PASS' if qc_pass else 'FAIL',
                     'missing_sample_info': ';'.join(gaps)})

    out = pd.DataFrame(rows, columns=['sample', 'status', 'removed_at', 'reason', 'patient',
                                      'timepoint', 'n_clones', 'n_cells', 'pseudobulk_qc',
                                      'missing_sample_info'])
    out.sort_values(['status', 'removed_at', 'sample'], ascending=[False, True, True]) \
       .to_csv(out_path, index=False)
    n_rm = int((out['status'] == 'REMOVED').sum())
    print(f"[Sample inclusion] {len(out) - n_rm} of {len(out)} units included, {n_rm} removed")


if __name__ == '__main__':
    main()
