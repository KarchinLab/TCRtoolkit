"""Regression tests for two review fixes:

- clonal_dynamics.py completes with header-only outputs when the samplesheet lacks the optional
  patient / timepoint / origin columns.
- clonal_plasticity.py joins pseudobulk-by-phenotype units (S1__CD8) to the cell export (S1).

Run: pytest tests/unit
"""
import random
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

BIN = Path(__file__).resolve().parents[2] / "bin"
DYNAMICS_OUTPUTS = [
    "clonotypes.csv", "expansion_counts.csv", "detailed_comparisons_expansion.csv",
    "expanded_clones_summary.csv", "contraction_counts.csv",
    "detailed_comparisons_contraction.csv", "contracting_clones_summary.csv",
]


def run(script, *args):
    return subprocess.run([sys.executable, str(BIN / script), *map(str, args)],
                          capture_output=True, text=True)


@pytest.fixture
def concat(tmp_path):
    rng = random.Random(1)
    rows = [dict(sample=s, junction_aa=f"CASS{i}F", v_call="TRBV1", j_call="TRBJ1",
                 duplicate_count=rng.randint(1, 50))
            for s in ("S1", "S2") for i in range(20)]
    path = tmp_path / "concat.tsv"
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)
    return path


def dynamics(concat, sheet, outdir):
    return run("clonal_dynamics.py", "--concat_cdr3", concat, "--sample_table", sheet,
               "--subject_col", "patient", "--timepoint_col", "timepoint",
               "--timepoint_order_col", "tp_rank", "--alias_col", "alias", "--outdir", outdir)


def test_dynamics_without_longitudinal_metadata_writes_header_only(tmp_path, concat):
    sheet = tmp_path / "sheet.csv"
    pd.DataFrame(dict(sample=["S1", "S2"], file=["a", "b"])).to_csv(sheet, index=False)
    res = dynamics(concat, sheet, tmp_path / "out")
    assert res.returncode == 0, res.stderr
    assert "lacks column" in res.stderr
    for name in DYNAMICS_OUTPUTS:
        assert len(pd.read_csv(tmp_path / "out" / name)) == 0, name


def test_dynamics_with_metadata_still_produces_results(tmp_path, concat):
    sheet = tmp_path / "sheet.csv"
    pd.DataFrame(dict(sample=["S1", "S2"], file=["a", "b"], patient=["P", "P"],
                      timepoint=["T1", "T2"], origin=["x", "x"])).to_csv(sheet, index=False)
    res = dynamics(concat, sheet, tmp_path / "out")
    assert res.returncode == 0, res.stderr
    assert len(pd.read_csv(tmp_path / "out" / "clonotypes.csv")) == 40
    assert len(pd.read_csv(tmp_path / "out" / "detailed_comparisons_expansion.csv")) > 0


@pytest.mark.parametrize("units,extra", [
    (["S1__CD8", "S2__CD8"], {"phenotype": ["CD8", "CD8"]}),   # --pseudobulk_by_phenotype
    (["S1", "S2"], {}),                                        # plain samplesheet
])
def test_plasticity_joins_base_sample(tmp_path, units, extra):
    rng = random.Random(1)
    cells = [dict(sample=s, patient="P", clone_id=f"c{c}", annot=rng.choice("AB"))
             for s in ("S1", "S2") for c in range(3) for _ in range(12)]
    pd.DataFrame(cells).to_csv(tmp_path / "cells.tsv", sep="\t", index=False)
    pd.DataFrame(dict(sample=units, patient=["P", "P"], timepoint=["T1", "T2"],
                      origin=["x", "x"], **extra)).to_csv(tmp_path / "sheet.csv", index=False)
    res = run("clonal_plasticity.py", "--cells", tmp_path / "cells.tsv",
              "--samplesheet", tmp_path / "sheet.csv", "--min-cells", 3, "--n-boot", 50,
              "--n-perm", 200, "--outdir", tmp_path / "out")
    assert res.returncode == 0, res.stderr
    out = pd.read_csv(tmp_path / "out" / "clonal_plasticity.tsv", sep="\t")
    assert len(out) == 3
