"""reference_match.py: beta-chain matching, V/J genes and CDR3 alpha used when available.
Run: pytest tests/unit"""
import subprocess
import sys
from pathlib import Path

import pandas as pd

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "reference_match.py"

CONCAT = pd.DataFrame({
    "sample": ["S1"] * 5 + ["S2"] * 2,
    "junction_aa": ["CASSAAF", "CASSAAF", "CASSBBF", "CAVXXF", "CASSCCF", "CASSAAF", "CASSDDF"],
    "v_call": ["TRBV5-1*01", "TRBV7-2", "TRBV9", "TRAV1-2", "TRBV6-1", "TRBV5-1", "TRBV2"],
    "j_call": ["TRBJ1-1", "TRBJ2-1", "TRBJ1-2", "TRAJ33", "TRBJ2-7", "TRBJ1-1", "TRBJ1-1"],
    "duplicate_count": [10, 10, 20, 50, 60, 30, 70],
})
SHEET = pd.DataFrame({"sample": ["S1", "S2"], "patient": ["P1", "P1"], "origin": ["Tumor", "Blood"],
                      "timepoint": ["0", "30"], "file": ["a", "b"]})


def run(tmp_path, ref, paired=None, key="auto"):
    CONCAT.to_csv(tmp_path / "concat.tsv", sep="\t", index=False)
    SHEET.to_csv(tmp_path / "sheet.csv", index=False)
    ref.to_csv(tmp_path / "ref.csv", index=False)
    cmd = [sys.executable, str(SCRIPT), "--concat", "concat.tsv", "--samplesheet", "sheet.csv",
           "--reference", "ref.csv", "--match-key", key]
    if paired is not None:
        paired.to_csv(tmp_path / "paired.tsv", sep="\t", index=False)
        cmd += ["--paired", "paired.tsv"]
    r = subprocess.run(cmd, cwd=tmp_path, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return (pd.read_csv(tmp_path / "reference_matches.tsv", sep="\t", dtype=str).fillna(""),
            pd.read_csv(tmp_path / "reference_overlap_summary.tsv", sep="\t"))


def test_beta_only_reports_all_reference_genes(tmp_path):
    ref = pd.DataFrame({"TCR_ Clonotype": ["CASSAAF", "CASSAAF", "CASSZZF"], "Patient": ["X1", "X2", "X3"],
                        "Putative Target": ["CMV", "CMV", "none"]})
    m, s = run(tmp_path, ref)
    assert set(m["match_key"]) == {"CDR3b"}
    assert set(m["sample"]) == {"S1", "S2"} and set(m["junction_aa"]) == {"CASSAAF"}
    assert m["ref_patient"].iloc[0] == "X1;X2"
    # the alpha-chain row (CAVXXF, TRAV) is not a clone of the run
    assert s[(s.level == "sample") & (s["id"] == "S1")]["clones"].iloc[0] == 3  # CASSAAF (two V genes) counts once on a CDR3b key


def test_genes_join_the_key_when_the_reference_has_them(tmp_path):
    ref = pd.DataFrame({"junction_aa": ["CASSAAF", "CASSAAF", "CASSBBF"],
                        "v_call": ["TCRBV05-01", "TRBV7-2", "TRBV1"],
                        "j_call": ["TCRBJ01-01", "TRBJ2-1", "TRBJ1-2"]})
    m, _ = run(tmp_path, ref)
    assert set(m["match_key"]) == {"CDR3b+TRBV+TRBJ"}
    # CASSBBF has another V gene in the run (TRBV9 vs TRBV1): no match
    assert set(m["junction_aa"]) == {"CASSAAF"}
    assert len(m) == 3  # S1 TRBV5-1, S1 TRBV7-2, S2 TRBV5-1
    assert set(m["ref_v_gene"]) == {"TRBV5-1", "TRBV7-2"}


def test_cdr3b_key_ignores_genes_but_still_reports_them(tmp_path):
    ref = pd.DataFrame({"junction_aa": ["CASSBBF"], "v_call": ["TRBV1"], "j_call": ["TRBJ1-2"]})
    m, _ = run(tmp_path, ref, key="cdr3b")
    assert set(m["match_key"]) == {"CDR3b"} and len(m) == 1
    assert m["v_gene"].iloc[0] == "TRBV9" and m["ref_v_gene"].iloc[0] == "TRBV1"


def test_alpha_beta_rows_match_on_both_chains_when_the_run_is_paired(tmp_path):
    ref = pd.DataFrame({"cdr3b": ["CASSAAF", "CASSAAF", "CASSCCF"], "cdr3a": ["CAVRRF", "CAVQQF", ""],
                        "trav": ["TRAV1-2", "TRAV3", ""]})
    paired = pd.DataFrame({"sample": ["S1", "S2"], "clone_id": ["A:CAVRRF|B:CASSAAF", "A:CAVNNF|B:CASSAAF"],
                           "n_cells": [5, 5]})
    m, s = run(tmp_path, ref, paired)
    ab = m[m["match_key"] == "CDR3a+CDR3b"]
    assert list(ab["sample"]) == ["S1"] and ab["cdr3_alpha"].iloc[0] == "CAVRRF"
    assert ab["ref_va_gene"].iloc[0] == "TRAV1-2"
    # the reference row without alpha is still matched on the beta chain
    assert list(m[m["match_key"] == "CDR3b"]["junction_aa"]) == ["CASSCCF"]
    assert set(s["match_key"]) == {"CDR3a+CDR3b", "CDR3b"}


def test_reference_alpha_ignored_without_paired_run(tmp_path):
    ref = pd.DataFrame({"cdr3b": ["CASSAAF"], "cdr3a": ["CAVRRF"]})
    m, _ = run(tmp_path, ref)
    assert set(m["match_key"]) == {"CDR3b"} and len(m) == 2
