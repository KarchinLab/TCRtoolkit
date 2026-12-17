#!/usr/bin/env python3
"""
Print `true` if the samplesheet describes a longitudinal design, else `false`.

Longitudinal = at least one patient (within one compartment) has two or more distinct
timepoints. Clonal dynamics and clonal plasticity compare timepoints, so without this they
are skipped. Rows without a timepoint (or, unless --origin-optional, without an origin) are
ignored, as clonal_dynamics.py ignores them. The reason goes to stderr.
"""
import argparse
import sys

import pandas as pd


def is_longitudinal(sheet, subject_col, timepoint_col, origin_col, origin_optional=False):
    need = [subject_col, timepoint_col] + ([] if origin_optional else [origin_col])
    missing = [c for c in need if c not in sheet.columns]
    if missing:
        return False, f"samplesheet has no column {', '.join(missing)}"
    d = sheet.copy()
    d[origin_col] = d[origin_col].fillna("all") if origin_col in d.columns else "all"
    d = d.dropna(subset=[subject_col, timepoint_col])
    d = d[d[timepoint_col].astype(str).str.strip() != ""]
    if d.empty:
        return False, f"no sample has a value in {subject_col} and {timepoint_col}"
    n = d.groupby([subject_col, origin_col])[timepoint_col].nunique()
    if (n >= 2).any():
        return True, "ok"
    return False, "no patient has two or more timepoints"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--samplesheet", required=True)
    ap.add_argument("--subject-col", default="patient")
    ap.add_argument("--timepoint-col", default="timepoint")
    ap.add_argument("--origin-col", default="origin")
    ap.add_argument("--origin-optional", action="store_true",
                    help="a missing origin column means one compartment (clonal plasticity)")
    a = ap.parse_args()
    ok, why = is_longitudinal(pd.read_csv(a.samplesheet), a.subject_col, a.timepoint_col,
                              a.origin_col, a.origin_optional)
    print("true" if ok else "false")
    if not ok:
        print(f"[HAS_LONGITUDINAL] no longitudinal design ({why}): timepoint analyses are skipped",
              file=sys.stderr)


if __name__ == "__main__":
    main()
