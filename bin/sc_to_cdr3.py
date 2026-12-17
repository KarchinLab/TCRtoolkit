#!/usr/bin/env python3
"""
Bridge: SC_TO_CDR3
Converts TCELL_INTEGRATION per-cell export_cells.tsv into the canonical TCRtoolkit
AIRR clonotype schema (per pseudobulk unit), bypassing ANNOTATE_PROCESS.

Pooling policy (integration design decision):
  * Default — pool by SAMPLE. Each sample is one unit; clonotypes are grouped by
    (junction_aa, v_call, j_call). Patient is carried as metadata so the shared
    PATIENT step pools per-patient for GIANA/GLIPH2/tcrdist clustering, and
    phenotype (annot) enters downstream via CLUSTER_TO_SC / CONGA / repertoire.
  * Optional (--by-phenotype) — secondary per-cell-type view. Units become
    (sample x annot), id = "{sample}__{annot}". Under-powered units are dropped
    later by PSEUDOBULK_QC (min clones/cells). Off by default.

Schema conformance: output columns + ORDER match ANNOTATE_PROCESS so the shared
bulk engine runs unmodified (positional sort/dedup: $1=junction_aa, $2=v_call):

    junction_aa, v_call, d_call, j_call, duplicate_count,
    junction_aa_length, duplicate_frequency_percent,
    sequence, sequence_id, junction, sample

Outputs:
    per_sample/{unit}_cdr3.tsv  — one file per pseudobulk unit
    concat_cdr3.tsv             — all units concatenated (input for ANNOTATE_SORT_CDR3)
    unit_map.csv                — unit -> sample/patient/phenotype/file (for meta building)
    paired_clones.tsv           — unit, clone_id (A:<CDR3a>|B:<CDR3b>), n_cells: the
                                  single-cell clone unit REPERTOIRE_METRICS works on
    pseudobulk_cells.tsv        — unit, sample, source, n_cells_tcr, n_cells_no_trb,
                                  n_cells_trb, n_clones_trb: cells entering and leaving the
                                  beta-chain pseudobulk (read by TCR_TRACKING)
"""

import sys
import os
import argparse
import pandas as pd

OUTPUT_COLS = [
    "junction_aa", "v_call", "d_call", "j_call",
    "duplicate_count", "junction_aa_length", "duplicate_frequency_percent",
    "sequence", "sequence_id", "junction", "sample",
]


def write_paired_clones(df):
    """
    Cells per (unit, paired clone). Unlike the beta-only pseudobulk this keeps alpha-only
    cells, so the repertoire metrics see every cell with a receptor. clone_id comes from
    TCELL_INTEGRATION ('A:<CDR3a>|B:<CDR3b>', first chain of each type per cell).
    """
    if 'clone_id' in df.columns:
        cid = df['clone_id']
    elif 'CTaa' in df.columns:
        cid = df['CTaa']
    else:
        print("[SC_TO_CDR3] no clone_id/CTaa column; paired_clones.tsv not written.")
        return
    cells = pd.DataFrame({'sample': df['unit'], 'clone_id': cid})
    cells = cells[cells['clone_id'].notna() & (cells['clone_id'].astype(str).str.strip() != '')]
    if 'has_tcr' in df.columns:
        cells = cells[df.loc[cells.index, 'has_tcr'].astype(str).str.upper().isin(['TRUE', '1'])]
    (cells.groupby(['sample', 'clone_id']).size().reset_index(name='n_cells')
          .to_csv('paired_clones.tsv', sep='\t', index=False))


TRACK_COLS = ['unit', 'sample', 'source', 'n_cells_tcr', 'n_cells_no_trb', 'n_cells_trb', 'n_clones_trb']


def has_receptor(df):
    """Cells of the export that carry a receptor (the export also lists GEX cells without one)."""
    if 'has_tcr' in df.columns:
        return df['has_tcr'].astype(str).str.upper().isin(['TRUE', '1'])
    mask = pd.Series(False, index=df.index)
    for c in ('cdr3a', 'cdr3b', 'junction_aa'):
        if c in df.columns:
            mask |= df[c].notna() & (df[c].astype(str).str.strip() != '')
    return mask


def main():
    ap = argparse.ArgumentParser(description="SC_TO_CDR3 bridge")
    ap.add_argument("export_cells", help="tcr_export_cells_with_embedding.tsv")
    ap.add_argument("--by-phenotype", action="store_true",
                    help="stratify pseudobulk units by cell-type (annot); off by default")
    ap.add_argument("--pheno-col", default="annot", help="phenotype column name")
    args = ap.parse_args()

    df = pd.read_csv(args.export_cells, sep='\t', low_memory=False)

    # Resolve CDR3b amino-acid sequence → junction_aa
    if 'cdr3b' in df.columns:
        df['junction_aa'] = df['cdr3b']
    elif 'junction_aa' in df.columns:
        df['junction_aa'] = df['junction_aa']
    else:
        raise ValueError("Export file must contain 'cdr3b' or 'junction_aa'.")

    # Resolve V / J gene calls, ensuring an IMGT allele suffix (e.g. TRBV10-3 -> TRBV10-3*01).
    # tcrdist3's reference db is keyed by allele and cannot map CDR1/CDR2 without one.
    def add_allele(g):
        if g is None or pd.isna(g) or str(g) in ('', 'None'):
            return g
        s = str(g)
        return s if '*' in s else f"{s}*01"

    df['v_call'] = (df['trbv'].apply(add_allele) if 'trbv' in df.columns else None)
    df['j_call'] = (df['trbj'].apply(add_allele) if 'trbj' in df.columns else None)

    if 'sample' not in df.columns:
        raise ValueError("Export file must contain a 'sample' column.")

    # Patient metadata (carried so PATIENT can pool per-patient); default to sample if absent.
    df['patient'] = df['patient'] if 'patient' in df.columns else df['sample']

    # Phenotype stratification (optional)
    by_pheno = args.by_phenotype and args.pheno_col in df.columns
    if args.by_phenotype and not by_pheno:
        print(f"[SC_TO_CDR3] --by-phenotype requested but column '{args.pheno_col}' "
              f"not found; falling back to sample-level pooling.")
    df['phenotype'] = df[args.pheno_col].astype(str) if by_pheno else ''
    df['unit'] = (df['sample'].astype(str) + '__' + df['phenotype']) if by_pheno else df['sample'].astype(str)

    write_paired_clones(df)

    # Cells with a receptor per unit, before the beta-chain filter below drops alpha-only cells.
    unit_sample = df.groupby('unit')['sample'].first().astype(str)
    n_tcr = df[has_receptor(df)].groupby('unit').size().rename('n_cells_tcr')

    # Keep only cells with a valid beta CDR3
    df = df[df['junction_aa'].notna() & (df['junction_aa'] != '') & (df['junction_aa'] != 'None')]
    print(f"[SC_TO_CDR3] {len(df)} cells with valid junction_aa across "
          f"{df['unit'].nunique()} unit(s) (by_phenotype={by_pheno}).")

    os.makedirs('per_sample', exist_ok=True)
    all_frames = []
    unit_rows = []

    for unit, grp in df.groupby('unit'):
        agg = (
            grp.groupby(['junction_aa', 'v_call', 'j_call'], dropna=False)
               .size()
               .reset_index(name='duplicate_count')
        )
        agg['d_call']      = ''
        total = agg['duplicate_count'].sum()
        agg['duplicate_frequency_percent'] = (agg['duplicate_count'] / total * 100).round(6) if total else 0.0
        agg['junction_aa_length'] = agg['junction_aa'].astype(str).str.len()
        agg['sequence']    = ''
        agg['sequence_id'] = agg['junction_aa']
        agg['junction']    = ''
        agg['sample']      = unit
        agg = agg[OUTPUT_COLS]

        out_path = f'per_sample/{unit}_cdr3.tsv'
        agg.to_csv(out_path, sep='\t', index=False)
        all_frames.append(agg)

        # First non-null patient / phenotype for this unit
        patient = grp['patient'].dropna().astype(str)
        patient = patient.iloc[0] if len(patient) else ''
        phenotype = grp['phenotype'].iloc[0] if len(grp) else ''
        unit_rows.append({'sample': unit, 'patient': patient,
                          'phenotype': phenotype, 'file': os.path.abspath(out_path)})
        print(f"[SC_TO_CDR3]   {unit}: {len(agg)} clonotypes (patient={patient}).")

    if not all_frames:
        raise ValueError("[SC_TO_CDR3] No clonotypes found after filtering.")

    n_trb = df.groupby('unit').size().rename('n_cells_trb')
    n_clones = pd.Series({f['sample'].iat[0]: len(f) for f in all_frames}, name='n_clones_trb', dtype=int)
    track = (pd.concat([n_tcr, n_trb, n_clones], axis=1).rename_axis('unit').reset_index())
    track['sample'] = track['unit'].map(unit_sample)
    for c in ('n_cells_tcr', 'n_cells_trb', 'n_clones_trb'):
        track[c] = track[c].fillna(0).astype(int)
    track['n_cells_no_trb'] = (track['n_cells_tcr'] - track['n_cells_trb']).clip(lower=0)
    track['source'] = 'gex'
    track[TRACK_COLS].to_csv('pseudobulk_cells.tsv', sep='\t', index=False)

    concat = pd.concat(all_frames, ignore_index=True)
    concat.to_csv('concat_cdr3.tsv', sep='\t', index=False)
    pd.DataFrame(unit_rows).to_csv('unit_map.csv', index=False)
    print(f"[SC_TO_CDR3] concat_cdr3.tsv ({len(concat)} rows), unit_map.csv ({len(unit_rows)} units) written.")


if __name__ == '__main__':
    main()
