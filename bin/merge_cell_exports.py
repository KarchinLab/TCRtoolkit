#!/usr/bin/env python3
"""
Bridge: MERGE_CELL_EXPORTS

On the VDJ+GEX route, libraries with no cells in the GEX object never reach
TCELL_INTEGRATION's per-cell export. VDJ_TO_BULK writes their cells separately
(vdj_cells_export.tsv: TCR fields, no cell state). This stacks the two so the cluster
mapping (CLUSTER_TO_SC) and the consensus cover every library:

    GEX cells       has_gex = TRUE   (cell state, embedding, ...)
    VDJ-only cells  has_gex = FALSE  (annot empty: no cell state)

Columns are the union of both tables, the GEX export's first. Cell-state analyses keep
reading the GEX export itself, so the VDJ-only cells never enter them.

Usage: merge_cell_exports.py <gex_export.tsv> [<vdj_cells_export.tsv>] --out FILE
"""
import argparse
import os

import pandas as pd


def read(path):
    if not path or not os.path.exists(path) or os.path.getsize(path) == 0:
        return None
    return pd.read_csv(path, sep="\t", dtype=str, low_memory=False, keep_default_na=False)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("gex_export")
    ap.add_argument("vdj_export", nargs="?", default=None)
    ap.add_argument("--out", default="cluster_export_cells.tsv")
    a = ap.parse_args()

    gex = read(a.gex_export)
    if gex is None:
        raise SystemExit(f"[MERGE_CELL_EXPORTS] GEX export is empty or missing: {a.gex_export}")
    gex["has_gex"] = "TRUE"

    vdj = read(a.vdj_export)
    if vdj is not None and len(vdj):
        # A library is either in the GEX object or not; guard against both copies anyway.
        overlap = set(vdj["sample"]) & set(gex["sample"])
        if overlap:
            print(f"[MERGE_CELL_EXPORTS] dropping VDJ-only rows of {len(overlap)} sample(s) "
                  f"already in the GEX export: {', '.join(sorted(overlap))}")
            vdj = vdj[~vdj["sample"].isin(overlap)]
        vdj["has_gex"] = "FALSE"
        cols = list(gex.columns) + [c for c in vdj.columns if c not in gex.columns]
        out = pd.concat([gex.reindex(columns=cols), vdj.reindex(columns=cols)], ignore_index=True)
    else:
        out = gex

    dup = out["cell_id"].duplicated()
    if dup.any():
        raise SystemExit(f"[MERGE_CELL_EXPORTS] {dup.sum()} duplicated cell_id(s), e.g. "
                         f"{out.loc[dup, 'cell_id'].iloc[0]}")
    out.to_csv(a.out, sep="\t", index=False)
    n_vdj = int((out["has_gex"] == "FALSE").sum())
    print(f"[MERGE_CELL_EXPORTS] {len(out) - n_vdj} cells with GEX "
          f"({out.loc[out['has_gex'] == 'TRUE', 'sample'].nunique()} sample(s)) + {n_vdj} VDJ-only cells "
          f"({out.loc[out['has_gex'] == 'FALSE', 'sample'].nunique()} sample(s)) -> {a.out}")


if __name__ == "__main__":
    main()
