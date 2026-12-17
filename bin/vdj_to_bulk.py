#!/usr/bin/env python3
"""
Bridge 3: VDJ_TO_BULK
Converts VDJ_QC's contigs_after_qc.tsv (per-contig, one row per chain per cell)
into per-sample AIRR-format TSVs for TCRtoolkit. Used on the VDJ-only route for every
library, and on the VDJ+GEX route for the libraries with no cells in the GEX object
(--exclude-samples lists the ones that do), so those still get every TCR-only analysis.

Input columns expected (from VDJ_QC notebook):
    sample, barcode, chain, cdr3, v_gene, j_gene
    optionally: patient_id, condition, timepoint, cdr3_nt

Only TRB (beta) chain rows are used for the per-sample tables.

Usage:
    vdj_to_bulk.py <contigs_after_qc.tsv> [<sample_col>] [--sample-sheet CSV]
                   [--exclude-samples TSV] [--cells-export]

Outputs:
    bulk_samples/<sample>_bulk.tsv   — one AIRR TSV per sample
    synthetic_samplesheet.csv        — TCRtoolkit-compatible samplesheet
    paired_clones.tsv                — sample, clone_id (A:<CDR3a>|B:<CDR3b>), n_cells:
                                       the single-cell clone unit REPERTOIRE_METRICS uses
    vdj_cells_export.tsv             — with --cells-export: one row per cell, in the
                                       per-cell export schema of TCELL_INTEGRATION, with no
                                       cell state (annot empty, has_gex FALSE)

    pseudobulk_cells.tsv             — unit, sample, source, n_cells_tcr, n_cells_no_trb,
                                       n_cells_trb, n_clones_trb: cells entering and leaving
                                       the beta-chain pseudobulk (read by TCR_TRACKING)

With --exclude-samples every output may legitimately be empty (all libraries have GEX):
the tables are then written with their header only and bulk_samples/ stays empty.
"""

import sys
import os
import pandas as pd


META_COLS = ['patient_id', 'condition', 'timepoint']

# Per-cell export schema shared with TCELL_INTEGRATION's tcr_export_cells_with_embedding.tsv
# (MERGE_CELL_EXPORTS stacks the two).
CELL_EXPORT_COLS = ['cell_id', 'sample', 'patient', 'condition', 'timepoint', 'annot', 'CTaa',
                    'clone_id', 'clone_size', 'paired_tcr', 'has_tcr', 'cdr3a', 'cdr3b',
                    'trav', 'trbv', 'traj', 'trbj', 'has_gex']


def cell_chains(df, sample_col):
    """One row per (sample, barcode): first alpha and first beta chain of the cell."""
    c = df[df['cdr3'].notna() & (df['cdr3'].astype(str) != 'NA')]
    key = [sample_col, 'barcode']
    cols = {'cdr3': 'cdr3', 'v_gene': 'v', 'j_gene': 'j'}
    parts = []
    for chain, tag in (('TRA', 'a'), ('TRB', 'b')):
        sub = c[c['chain'] == chain]
        agg = {k: 'first' for k in cols if k in sub.columns}
        g = sub.groupby(key, sort=False).agg(agg)
        g.columns = [f"{cols[k]}{tag}" for k in g.columns]
        parts.append(g)
    cells = pd.concat(parts, axis=1).reset_index()
    for col in ('cdr3a', 'cdr3b', 'va', 'vb', 'ja', 'jb'):
        if col not in cells.columns:
            cells[col] = pd.NA
    # The clone_id TCELL_INTEGRATION builds on the GEX route: 'A:<a>|B:<b>', or the single
    # chain the cell has. Keeping one definition makes both single-cell routes comparable.
    cells['clone_id'] = [
        f"A:{x}|B:{y}" if pd.notna(x) and pd.notna(y) else (f"B:{y}" if pd.notna(y) else f"A:{x}")
        for x, y in zip(cells['cdr3a'], cells['cdr3b'])
    ]
    return cells


def write_paired_clones(df, sample_col):
    """Cells per (sample, paired clone) - the single-cell clone unit REPERTOIRE_METRICS uses."""
    if 'barcode' not in df.columns:
        print("[Bridge 3] no barcode column; paired_clones.tsv not written.")
        return
    cells = cell_chains(df, sample_col) if len(df) else pd.DataFrame(columns=[sample_col, 'clone_id'])
    (cells.groupby([sample_col, 'clone_id']).size().reset_index(name='n_cells')
          .rename(columns={sample_col: 'sample'})
          .reindex(columns=['sample', 'clone_id', 'n_cells'])
          .to_csv('paired_clones.tsv', sep='\t', index=False))


def write_cells_export(df, sample_col, meta_lookup):
    """Per-cell rows for libraries without GEX: TCR fields only, no cell state."""
    if 'barcode' not in df.columns or not len(df):
        pd.DataFrame(columns=CELL_EXPORT_COLS).to_csv('vdj_cells_export.tsv', sep='\t', index=False)
        return
    cells = cell_chains(df, sample_col).rename(columns={sample_col: 'sample'})

    def meta(sample, keys):
        r = meta_lookup.get(str(sample))
        for k in keys:
            if r is not None and k in r.index and pd.notna(r[k]) and str(r[k]) != '':
                return str(r[k])
        return ''

    samples = cells['sample'].astype(str)
    out = pd.DataFrame({
        # Prefixed with the sample: barcodes repeat across 10x libraries.
        'cell_id':   samples + '_' + cells['barcode'].astype(str),
        'sample':    samples,
        'patient':   [meta(s, ('patient_id', 'patient', 'subject_id', 'subject')) or s for s in samples],
        'condition': [meta(s, ('condition',)) for s in samples],
        'timepoint': [meta(s, ('timepoint',)) for s in samples],
        'annot':     '',            # no GEX -> no cell state
        'CTaa':      cells['clone_id'],
        'clone_id':  cells['clone_id'],
        'paired_tcr': (cells['cdr3a'].notna() & cells['cdr3b'].notna()).map({True: 'TRUE', False: 'FALSE'}),
        'has_tcr':   'TRUE',
        'cdr3a':     cells['cdr3a'],
        'cdr3b':     cells['cdr3b'],
        'trav':      cells['va'],
        'trbv':      cells['vb'],
        'traj':      cells['ja'],
        'trbj':      cells['jb'],
        'has_gex':   'FALSE',
    })
    # Cells of the clone across these libraries, as TCELL_INTEGRATION counts across its own.
    out['clone_size'] = out.groupby('clone_id')['cell_id'].transform('size')
    out[CELL_EXPORT_COLS].to_csv('vdj_cells_export.tsv', sep='\t', index=False)
    print(f"[Bridge 3] vdj_cells_export.tsv: {len(out)} cells from {out['sample'].nunique()} sample(s)")


TRACK_COLS = ['unit', 'sample', 'source', 'n_cells_tcr', 'n_cells_no_trb', 'n_cells_trb', 'n_clones_trb']


def n_cells(df, sample_col):
    """Cells per sample: distinct barcodes (contig rows when there is no barcode column)."""
    if df.empty:
        return pd.Series(dtype=int)
    if 'barcode' in df.columns:
        return df.groupby(sample_col)['barcode'].nunique()
    return df.groupby(sample_col).size()


def write_tracking(df_all, df_trb, n_clones, sample_col):
    """Cells with a receptor per sample, and how many of them carry the beta chain the
    pseudobulk is built from (alpha-only cells leave here)."""
    has_cdr3 = df_all[df_all['cdr3'].notna() & (df_all['cdr3'].astype(str) != 'NA')]
    t = pd.concat([n_cells(has_cdr3, sample_col).rename('n_cells_tcr'),
                   n_cells(df_trb, sample_col).rename('n_cells_trb'),
                   pd.Series(n_clones, name='n_clones_trb', dtype=int)], axis=1)
    t = t.rename_axis('sample').reset_index()
    for c in ('n_cells_tcr', 'n_cells_trb', 'n_clones_trb'):
        t[c] = t[c].fillna(0).astype(int) if c in t.columns else 0
    t['n_cells_no_trb'] = (t['n_cells_tcr'] - t['n_cells_trb']).clip(lower=0)
    t['unit'] = t['sample']
    t['source'] = 'vdj'
    t.reindex(columns=TRACK_COLS).to_csv('pseudobulk_cells.tsv', sep='\t', index=False)


def read_exclude(path):
    """Sample names to leave out: the `sample` column of a TSV/CSV (e.g. the GEX export)."""
    if not path or not os.path.exists(path) or os.path.getsize(path) == 0:
        return set()
    sep = ',' if path.endswith('.csv') else '\t'
    ex = pd.read_csv(path, sep=sep, usecols=lambda c: c == 'sample', dtype=str)
    return set(ex['sample'].dropna().astype(str)) if 'sample' in ex.columns else set()


def main():
    import argparse
    ap = argparse.ArgumentParser(description="VDJ_TO_BULK bridge")
    ap.add_argument("contigs_after_qc")
    ap.add_argument("sample_col", nargs="?", default="sample")
    ap.add_argument("--sample-sheet", default=None,
                    help="user SC sample sheet (CSV); patient_id/condition/timepoint are "
                         "joined from here by sample when the contigs lack them")
    ap.add_argument("--exclude-samples", default=None,
                    help="TSV/CSV whose `sample` column lists libraries to leave out (the "
                         "VDJ+GEX route passes the GEX export: those libraries are pseudobulked "
                         "from their integrated cells instead)")
    ap.add_argument("--cells-export", action="store_true",
                    help="also write vdj_cells_export.tsv (per-cell rows, no cell state)")
    args = ap.parse_args()

    contigs_file = args.contigs_after_qc
    sample_col   = args.sample_col

    # Optional per-sample metadata from the user's sample sheet (keyed by 'sample').
    meta_lookup = {}
    if args.sample_sheet:
        ss_in = pd.read_csv(args.sample_sheet, dtype=str)
        key = 'sample' if 'sample' in ss_in.columns else ss_in.columns[0]
        for _, r in ss_in.iterrows():
            meta_lookup[str(r[key])] = r

    df = pd.read_csv(contigs_file, sep='\t', low_memory=False)

    required = {'chain', 'cdr3', sample_col}
    missing  = required - set(df.columns)
    if missing:
        raise ValueError(f"contigs_after_qc.tsv is missing columns: {missing}. "
                         f"Available: {list(df.columns)}")

    df[sample_col] = df[sample_col].astype(str)
    exclude = read_exclude(args.exclude_samples)
    if args.exclude_samples:
        kept = sorted(set(df[sample_col]) - exclude)
        print(f"[Bridge 3] {len(exclude)} sample(s) have GEX and are pseudobulked from their "
              f"integrated cells; {len(kept)} sample(s) without GEX handled here: "
              f"{', '.join(kept) if kept else 'none'}")
        df = df[~df[sample_col].isin(exclude)]

    write_paired_clones(df, sample_col)
    if args.cells_export:
        write_cells_export(df, sample_col, meta_lookup)

    # keep beta chain only, drop rows with no CDR3
    df_all = df
    df = df[df['chain'] == 'TRB'].copy()
    df = df[df['cdr3'].notna() & (df['cdr3'].astype(str) != 'NA')]
    n_clones = {}

    os.makedirs('bulk_samples', exist_ok=True)
    if df.empty:
        write_tracking(df_all, df, n_clones, sample_col)
        if not args.exclude_samples:
            raise ValueError("No TRB rows found in contigs_after_qc.tsv after filtering.")
        # Every library has GEX: nothing to pseudobulk here.
        pd.DataFrame(columns=['sample', 'file'] + META_COLS).to_csv('synthetic_samplesheet.csv', index=False)
        print("[Bridge 3] no libraries without GEX; nothing to pseudobulk")
        return

    # Ensure gene calls carry an IMGT allele suffix (e.g. TRBV10-3 -> TRBV10-3*01).
    # Cell Ranger reports bare gene names, but tcrdist3's reference db is keyed by allele
    # and cannot map CDR1/CDR2 without it (empty clones -> crash). *01 is the safe default,
    # matching tcrdist3_matrix.py's own *00 -> *01 fallback.
    def add_allele(g):
        if g is None or pd.isna(g) or str(g) == '' or str(g) == 'None':
            return g
        s = str(g)
        return s if '*' in s else f"{s}*01"

    df['junction_aa'] = df['cdr3'].str.upper()
    df['v_call']      = (df['v_gene'] if 'v_gene' in df.columns else None)
    df['d_call']      = df['d_gene'] if 'd_gene' in df.columns else None
    df['j_call']      = df['j_gene'] if 'j_gene' in df.columns else None
    df['sequence']    = df['cdr3_nt'] if 'cdr3_nt' in df.columns else df['junction_aa']

    if 'v_gene' in df.columns:
        df['v_call'] = df['v_call'].apply(add_allele)
    if 'j_gene' in df.columns:
        df['j_call'] = df['j_call'].apply(add_allele)

    samplesheet_rows = []

    # Cell Ranger leaves d_gene unset for most beta chains (the D region is short and often
    # unassignable), and pandas' groupby drops rows whose key is NaN. Grouping on d_call
    # therefore discarded ~86% of TRB contigs silently — whole samples where no chain had a
    # D call came out empty. Normalise to '' and keep NaN keys (sc_to_cdr3.py already does).
    df['d_call'] = df['d_call'].fillna('') if 'd_call' in df.columns else ''

    for sample, grp in df.groupby(sample_col):
        agg = (
            grp.groupby(['junction_aa', 'v_call', 'd_call', 'j_call'], dropna=False)
               .agg(
                   duplicate_count=('barcode', 'count'),
                   sequence=('sequence', 'first')
               )
               .reset_index()
        )
        total = agg['duplicate_count'].sum()
        agg['duplicate_frequency_percent'] = (agg['duplicate_count'] / total * 100).round(6)
        agg['sequence_id']       = agg['junction_aa']
        agg['junction']          = agg['sequence']
        agg['junction_aa_length'] = agg['junction_aa'].str.len()
        agg['sample']            = sample

        # Canonical schema + ORDER matching ANNOTATE_PROCESS so the shared engine's
        # positional sort/dedup ($1=junction_aa, $2=v_call) works. See sc_to_cdr3.py.
        out_cols = [
            'junction_aa', 'v_call', 'd_call', 'j_call',
            'duplicate_count', 'junction_aa_length', 'duplicate_frequency_percent',
            'sequence', 'sequence_id', 'junction', 'sample',
        ]
        out_path = f'bulk_samples/{sample}_bulk.tsv'
        agg[out_cols].to_csv(out_path, sep='\t', index=False)
        n_clones[sample] = len(agg)

        row = {'sample': sample, 'file': os.path.abspath(out_path)}
        smeta = meta_lookup.get(str(sample))
        for col in META_COLS:
            val = ''
            # Prefer the contigs, then the user sample sheet.
            if col in grp.columns:
                nn = grp[col].dropna()
                val = nn.iloc[0] if len(nn) > 0 else ''
            if (val == '' or pd.isna(val)) and smeta is not None and col in smeta.index:
                val = smeta[col]
            row[col] = '' if pd.isna(val) else val
        # Never leave patient_id empty (it drives PATIENT grouping) — fall back to sample.
        if row.get('patient_id', '') in ('', None) or pd.isna(row.get('patient_id', '')):
            row['patient_id'] = sample
        samplesheet_rows.append(row)

    ss = pd.DataFrame(samplesheet_rows)
    ss.to_csv('synthetic_samplesheet.csv', index=False)
    write_tracking(df_all, df, n_clones, sample_col)

    print(f"[Bridge 3] Created {len(samplesheet_rows)} bulk sample files in bulk_samples/")
    print(f"[Bridge 3] Synthetic samplesheet written to synthetic_samplesheet.csv")


if __name__ == '__main__':
    main()
