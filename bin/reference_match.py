#!/usr/bin/env python3
"""
REFERENCE_MATCH: find the current run's clonotypes in an external reference clonotype table
(an earlier cohort or trial iteration, or published tumour-reactive / antigen-specific clones).

Reference input (--reference): ONE clone table, CSV or TSV (separator detected). It can be an
AIRR rearrangement table or any clone list. Columns are auto-detected (first match wins,
case-insensitive); only the CDR3 beta column is required:

    CDR3 beta (required)  junction_aa, cdr3_aa, cdr3aa, cdr3b, cdr3_b, cdr3_beta, cdr3,
                          aminoAcid, TCR_ Clonotype
    V / J beta (optional) v_call, v_gene, vGeneName, trbv  /  j_call, j_gene, jGeneName, trbj
    CDR3 alpha (optional) cdr3a, cdr3_a, cdr3_alpha
    V / J alpha (optional) trav, v_alpha  /  traj, j_alpha
    count (optional)      duplicate_count, templates, count, cloneCount
    freq (optional)       frequency, freq, productive_frequency, cloneFraction
    patient (optional)    patient, subject_id, subject, donor
    labels (optional)     antigen, epitope, label, putative_target, Putative Target, species
Rows of other chains (a V or J gene starting TRA / TRD / TRG) are ignored.

Matching (--match-key auto, the default): the TCR beta chain, then whatever else the data allow.
  * CDR3 beta amino acid is always matched exactly.
  * V beta and J beta genes are added to the key when the reference lists them for every row
    (compared at gene level, allele dropped; Adaptive names such as TCRBV05-01 are mapped to
    IMGT TRBV5-1).
  * Reference rows that also carry CDR3 alpha are matched on CDR3 alpha + CDR3 beta, provided the
    run has paired alpha/beta clones (--paired: the single-cell route's paired_clones.tsv).
    The run's paired table has no V/J genes, so this key is CDR3 only. Without paired data the
    alpha chain is not used and those rows are matched on the beta chain.
--match-key cdr3b matches on CDR3 beta alone, whatever else the reference has.
The reference's V / J genes (beta and alpha), and its patient and annotations, are reported
for every match whether or not they were part of the key; the `match_key` column of every
output says which key was used.

# TODO: similarity-based matching (TCRdist3 radius or GLIPH2 motif membership). It needs a
# cross-dataset distance step (reference x sample tcrdist3 rectangular matrix, or a GLIPH2
# run on the pooled sets) that the pipeline does not have yet; only exact matching is done.

Outputs:
  reference_matches.tsv            every (sample, reference clone) match, with the clone's
                                   count and frequency in both studies
  per_sample/<sample>_reference_matches.tsv   the same, split per sample
  reference_sample_metadata.tsv    the samplesheet's columns (timepoint, condition, origin...) per sample
  reference_overlap_summary.tsv    per sample and per patient x key: clone counts, shared
                                   clones, fraction of clones / repertoire shared, Jaccard and
                                   Morisita-Horn (the latter only when the reference has counts
                                   or frequencies)
"""

import argparse
import gzip
import os
import re
import sys

import numpy as np
import pandas as pd

CANDIDATES = {
    "cdr3b": ["junction_aa", "cdr3_aa", "cdr3aa", "cdr3b", "cdr3_b", "cdr3_beta", "cdr3.beta", "cdr3",
              "aminoacid", "amino_acid", "tcr_ clonotype", "tcr_clonotype", "clonotype"],
    "cdr3a": ["cdr3a", "cdr3_a", "cdr3_alpha", "cdr3.alpha", "cdr3alpha"],
    "vb": ["v_call", "v_gene", "vgenename", "v_gene_name", "trbv", "vb", "v_b", "v"],
    "jb": ["j_call", "j_gene", "jgenename", "j_gene_name", "trbj", "jb", "j_b", "j"],
    "va": ["trav", "va", "v_a", "v_alpha"],
    "ja": ["traj", "ja", "j_a", "j_alpha"],
    "count": ["duplicate_count", "templates", "count", "counts", "clonecount", "clone_count"],
    "freq": ["frequency", "freq", "productive_frequency", "clonefraction", "clone_fraction"],
    "patient": ["patient", "patient_id", "subject_id", "subject", "donor"],
    "labels": ["antigen", "epitope", "antigen.epitope", "label", "putative_target", "putative target",
               "species", "antigen.species", "category"],
}
PATIENT_CANDIDATES = ("patient", "patient_id", "subject_id", "subject", "donor")

MATCH_COLS = ["sample", "patient", "study", "match_key", "junction_aa", "cdr3_alpha", "v_gene", "j_gene",
              "count", "freq", "ref_count", "ref_freq", "ref_patient", "ref_labels",
              "ref_v_gene", "ref_j_gene", "ref_cdr3_alpha", "ref_va_gene", "ref_ja_gene"]
SUMMARY_COLS = ["level", "id", "patient", "study", "match_key", "clones", "reference_clones",
                "shared_clones", "frac_clones_shared", "frac_repertoire_shared",
                "frac_reference_clones_found", "frac_reference_repertoire_found",
                "jaccard", "morisita_horn"]
KEY_NAMES = {"junction_aa": "CDR3b", "cdr3_alpha": "CDR3a", "v_gene": "TRBV", "j_gene": "TRBJ"}


def gene(x, seg: str) -> str:
    """Gene-level IMGT call: first of an ambiguous list, allele dropped, Adaptive names mapped."""
    if pd.isna(x) or str(x).strip() == "":
        return ""
    s = str(x).split(",")[0].split("*")[0].strip().upper()
    m = re.match(rf"^TCR([ABDG]){seg}0*(\d+)(?:-0*(\d+))?", s)
    if m:  # Adaptive: TCRBV05-01 -> TRBV5-1
        s = f"TR{m.group(1)}{seg}{m.group(2)}" + (f"-{m.group(3)}" if m.group(3) else "")
    return s


def clean_cdr3(x) -> str:
    return re.sub(r"[^A-Z]", "", str(x).upper()) if pd.notna(x) else ""


def other_chain(v: pd.Series, j: pd.Series) -> pd.Series:
    """Rows of the alpha / delta / gamma chain, judged by the V gene (J gene if V is empty)."""
    g = v.where(v != "", j)
    return g.str.startswith(("TRA", "TRD", "TRG"))


def join_unique(s, sep=";") -> str:
    return sep.join(dict.fromkeys(x for x in s if x))


def find_col(df: pd.DataFrame, kind: str):
    lower = {c.strip().lower(): c for c in df.columns}
    return next((lower[c] for c in CANDIDATES[kind] if c in lower), None)


def read_table(path: str) -> pd.DataFrame:
    """CSV or TSV: the separator is the more frequent of tab and comma in the header line."""
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        header = fh.readline()
    sep = "\t" if header.count("\t") > header.count(",") else ","
    return pd.read_csv(path, sep=sep, dtype=str, low_memory=False)


def load_reference(path: str) -> pd.DataFrame:
    raw = read_table(path)
    cdr3 = find_col(raw, "cdr3b")
    if cdr3 is None:
        raise SystemExit(f"[REFERENCE_MATCH] {path}: no CDR3 beta amino-acid column found "
                         f"(looked for {CANDIDATES['cdr3b']}); columns: {list(raw.columns)}")
    cols = {k: find_col(raw, k) for k in ("cdr3a", "vb", "jb", "va", "ja", "count", "freq", "patient", "labels")}

    def col(k, fn):
        return raw[cols[k]].map(fn) if cols[k] else pd.Series("", index=raw.index)

    ref = pd.DataFrame({
        "junction_aa": raw[cdr3].map(clean_cdr3),
        "cdr3_alpha": col("cdr3a", clean_cdr3),
        "v_gene": col("vb", lambda x: gene(x, "V")),
        "j_gene": col("jb", lambda x: gene(x, "J")),
        "ref_va_gene": col("va", lambda x: gene(x, "V")),
        "ref_ja_gene": col("ja", lambda x: gene(x, "J")),
        "ref_count": pd.to_numeric(raw[cols["count"]], errors="coerce") if cols["count"] else np.nan,
        "ref_freq": pd.to_numeric(raw[cols["freq"]], errors="coerce") if cols["freq"] else np.nan,
        "ref_patient": raw[cols["patient"]].fillna("").astype(str) if cols["patient"] else "",
        "ref_labels": col("labels", lambda x: re.sub(r"\s+", " ", str(x)).strip() if pd.notna(x) else ""),
    })
    n_all = len(ref)
    ref = ref[(ref["junction_aa"] != "") & ~other_chain(ref["v_gene"], ref["j_gene"])].copy()
    ref["ref_v_gene"], ref["ref_j_gene"], ref["ref_cdr3_alpha"] = ref["v_gene"], ref["j_gene"], ref["cdr3_alpha"]
    if ref["ref_freq"].isna().all() and ref["ref_count"].notna().any():
        ref["ref_freq"] = ref["ref_count"] / ref["ref_count"].sum()
    ref.attrs["study"] = os.path.splitext(os.path.basename(re.sub(r"\.gz$", "", path)))[0]
    print(f"[REFERENCE_MATCH] {ref.attrs['study']}: {len(ref)} of {n_all} rows kept "
          f"(cdr3b={cdr3}, " + ", ".join(f"{k}={v}" for k, v in cols.items()) + ")")
    return ref


def load_run(concat: str, meta: pd.DataFrame, subj) -> pd.DataFrame:
    """The run's beta clones: one row per sample x CDR3 x V x J."""
    cur = pd.read_csv(concat, sep="\t", dtype={"sample": str, "junction_aa": str, "v_call": str, "j_call": str},
                      usecols=lambda c: c in {"sample", "junction_aa", "v_call", "j_call", "duplicate_count"})
    cur["junction_aa"] = cur["junction_aa"].map(clean_cdr3)
    cur["v_gene"] = cur["v_call"].map(lambda x: gene(x, "V")) if "v_call" in cur else ""
    cur["j_gene"] = cur["j_call"].map(lambda x: gene(x, "J")) if "j_call" in cur else ""
    cur = cur[(cur["junction_aa"] != "") & ~other_chain(cur["v_gene"], cur["j_gene"])]
    cur = cur.rename(columns={"duplicate_count": "count"})
    cur["patient"] = cur["sample"].map(meta.set_index("sample")[subj]).fillna("") if subj else ""
    return cur.groupby(["sample", "patient", "junction_aa", "v_gene", "j_gene"], as_index=False)["count"].sum()


def load_paired(path: str, meta: pd.DataFrame, subj) -> pd.DataFrame:
    """The run's paired alpha/beta clones (paired_clones.tsv: sample, clone_id 'A:<a>|B:<b>', n_cells)."""
    pc = pd.read_csv(path, sep="\t", dtype=str)
    ab = pc["clone_id"].str.extract(r"^A:(.*)\|B:(.*)$")
    pc["count"] = pd.to_numeric(pc["n_cells"], errors="coerce").fillna(0)
    pc["cdr3_alpha"] = ab[0].fillna("").map(lambda x: clean_cdr3(re.split(r"[;,]", x)[0]))
    pc["junction_aa"] = ab[1].fillna("").map(lambda x: clean_cdr3(re.split(r"[;,]", x)[0]))
    pc["patient"] = pc["sample"].map(meta.set_index("sample")[subj]).fillna("") if subj else ""
    return pc[["sample", "patient", "cdr3_alpha", "junction_aa", "count"]]


def morisita_horn(a: np.ndarray, b: np.ndarray) -> float:
    if np.nansum(a) == 0 or np.nansum(b) == 0:
        return float("nan")
    pa, pb = a / a.sum(), b / b.sum()
    den = (pa ** 2).sum() + (pb ** 2).sum()
    return float(2 * (pa * pb).sum() / den) if den > 0 else float("nan")


def summarise(c: pd.DataFrame, r: pd.DataFrame, key: list, total: float, level: str, ident: str,
              patient: str, study: str, key_name: str) -> dict:
    """c: one sample's (or patient's) clones keyed by `key` with `count`; total: all its molecules."""
    c = c.groupby(key, as_index=False)["count"].sum()
    m = c.merge(r[key + ["ref_freq"]], on=key, how="inner")
    n_c, n_r, n_s = len(c), len(r), len(m)
    if r["ref_freq"].notna().any():
        allk = c.merge(r[key + ["ref_freq"]], on=key, how="outer")
        mh = morisita_horn(allk["count"].fillna(0).to_numpy(float), allk["ref_freq"].fillna(0).to_numpy(float))
        ref_rep = m["ref_freq"].sum() / r["ref_freq"].sum() if r["ref_freq"].sum() else np.nan
    else:
        mh, ref_rep = np.nan, np.nan
    return {"level": level, "id": ident, "patient": patient, "study": study, "match_key": key_name,
            "clones": n_c, "reference_clones": n_r, "shared_clones": n_s,
            "frac_clones_shared": n_s / n_c if n_c else np.nan,
            "frac_repertoire_shared": float(m["count"].sum() / total) if total else np.nan,
            "frac_reference_clones_found": n_s / n_r if n_r else np.nan,
            "frac_reference_repertoire_found": ref_rep,
            "jaccard": n_s / (n_c + n_r - n_s) if (n_c + n_r - n_s) else np.nan,
            "morisita_horn": mh}


def match_tier(cur: pd.DataFrame, ref: pd.DataFrame, key: list, study: str, report: list):
    """Exact match of the run's clones (`cur`, with count) on `key`. Returns (matches, summary rows).
    `report`: run columns outside the key carried into the matches (joined when a key collapses them)."""
    key_name = "+".join(KEY_NAMES[k] for k in key)
    tot = cur.groupby("sample")["count"].sum()
    agg = {"count": ("count", "sum"), **{c: (c, join_unique) for c in report if c not in key}}
    ck = cur.groupby(["sample", "patient"] + key, as_index=False).agg(**agg)
    ck["freq"] = ck["count"] / ck["sample"].map(tot)

    # Reference clones collapsed on the key: labels, patients and every V / J gene joined.
    def uniq(s):
        return join_unique(sorted(set(s)))
    rk = ref.groupby(key, as_index=False).agg(
        ref_count=("ref_count", lambda s: s.sum(min_count=1)),
        ref_freq=("ref_freq", lambda s: s.sum(min_count=1)),
        ref_patient=("ref_patient", uniq),
        ref_labels=("ref_labels", lambda s: join_unique(s, " ; ")),
        ref_v_gene=("ref_v_gene", uniq), ref_j_gene=("ref_j_gene", uniq),
        ref_cdr3_alpha=("ref_cdr3_alpha", uniq),
        ref_va_gene=("ref_va_gene", uniq), ref_ja_gene=("ref_ja_gene", uniq))

    m = ck.merge(rk, on=key, how="inner")
    m["study"], m["match_key"] = study, key_name

    rows = []
    for (sample, patient), sdf in ck.groupby(["sample", "patient"]):
        rows.append(summarise(sdf, rk, key, tot[sample], "sample", sample, patient, study, key_name))
    samples = ck.drop_duplicates("sample")
    patient_total = samples.assign(t=samples["sample"].map(tot)).groupby("patient")["t"].sum()
    for patient, pdf in ck.groupby("patient"):
        if patient:
            rows.append(summarise(pdf, rk, key, patient_total[patient], "patient", patient, patient, study, key_name))
    return m, rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--concat", required=True, help="concatenated_cdr3_sorted.tsv of this run")
    ap.add_argument("--samplesheet", required=True, help="this run's samplesheet CSV")
    ap.add_argument("--reference", required=True, help="reference clone table (CSV or TSV)")
    ap.add_argument("--paired", default=None,
                    help="paired_clones.tsv (sample, clone_id 'A:<a>|B:<b>', n_cells) of a single-cell run, "
                         "to match reference clones that have CDR3 alpha on alpha + beta")
    ap.add_argument("--subject-col", default="patient")
    ap.add_argument("--match-key", default="auto", choices=["auto", "cdr3b"])
    args = ap.parse_args()

    ref = load_reference(args.reference)
    study = ref.attrs["study"]
    meta = pd.read_csv(args.samplesheet, dtype=str).fillna("")
    subj = next((c for c in (args.subject_col,) + PATIENT_CANDIDATES if c in meta.columns), None)
    cur = load_run(args.concat, meta, subj)
    paired = (load_paired(args.paired, meta, subj)
              if args.paired and os.path.exists(args.paired) and os.path.getsize(args.paired) > 0 else None)
    if paired is not None:
        paired = paired[(paired["cdr3_alpha"] != "") & (paired["junction_aa"] != "")]
        if not paired["sample"].isin(cur["sample"]).any():
            print("[REFERENCE_MATCH] paired clones share no sample with the run's clone table; ignored",
                  file=sys.stderr)
            paired = None

    # Reference rows with CDR3 alpha match alpha + beta when the run has paired clones.
    auto = args.match_key == "auto"
    has_alpha = ref["cdr3_alpha"] != ""
    tiers = []
    if auto and has_alpha.any() and paired is not None:
        tiers.append((paired, ref[has_alpha], ["cdr3_alpha", "junction_aa"], []))
        ref_b = ref[~has_alpha]
    else:
        if auto and has_alpha.any():
            print("[REFERENCE_MATCH] the reference has CDR3 alpha but the run has no paired alpha/beta "
                  "clones: matching on the beta chain", file=sys.stderr)
        ref_b = ref
    if len(ref_b):
        key = ["junction_aa"]
        for g in ("v_gene", "j_gene"):
            # A gene joins the key only when both sides have it (the reference for every row).
            if auto and (ref_b[g] != "").all() and (cur[g] != "").any():
                key.append(g)
        tiers.append((cur, ref_b, key, ["v_gene", "j_gene"]))

    matches, summary = [], []
    for run_clones, ref_t, key, report in tiers:
        m, rows = match_tier(run_clones, ref_t, key, study, report)
        print(f"[REFERENCE_MATCH] {study}: key {'+'.join(KEY_NAMES[k] for k in key)}, "
              f"{len(ref_t)} reference rows, {len(m)} match row(s)")
        matches.append(m)
        summary.extend(rows)

    mt = (pd.concat(matches, ignore_index=True) if matches else pd.DataFrame()).reindex(columns=MATCH_COLS)
    mt = mt.sort_values(["match_key", "sample", "freq"], ascending=[True, True, False])
    mt.to_csv("reference_matches.tsv", sep="\t", index=False)
    os.makedirs("per_sample", exist_ok=True)
    for sample in cur["sample"].unique():
        mt[mt["sample"] == sample].to_csv(f"per_sample/{sample}_reference_matches.tsv", sep="\t", index=False)
    # The run's sample metadata (timepoint, condition, origin, ...) for the report's figures.
    meta[meta["sample"].isin(cur["sample"])].drop(columns=["file"], errors="ignore") \
        .to_csv("reference_sample_metadata.tsv", sep="\t", index=False)
    pd.DataFrame(summary).reindex(columns=SUMMARY_COLS).to_csv("reference_overlap_summary.tsv", sep="\t", index=False)
    print(f"[REFERENCE_MATCH] {len(mt)} match row(s) across {mt['sample'].nunique()} sample(s)")


if __name__ == "__main__":
    sys.exit(main())
