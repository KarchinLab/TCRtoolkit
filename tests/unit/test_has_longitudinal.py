"""has_longitudinal.py decides whether clonal dynamics / plasticity run; the dynamics markers
in the notebooks decide what the reports show. Run: pytest tests/unit"""
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "bin" / "has_longitudinal.py"
NOTEBOOKS = [
    ROOT / "notebooks" / "template_discovery_brief.qmd",
    ROOT / "notebooks" / "template_overlap.qmd",
    ROOT / "modules" / "scratch" / "MASTER_SUMMARY" / "Master_Summary_Report.qmd",
    ROOT / "modules" / "scratch" / "MASTER_SUMMARY" / "_sc_gex.qmd",
]


def check(tmp_path, rows, *extra):
    sheet = tmp_path / "sheet.csv"
    pd.DataFrame(rows).to_csv(sheet, index=False)
    r = subprocess.run([sys.executable, str(SCRIPT), "--samplesheet", str(sheet), *extra],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r.stdout.strip(), r.stderr


def sheet(patient, timepoint, origin=None):
    d = dict(sample=[f"S{i}" for i in range(len(patient))], patient=patient, timepoint=timepoint)
    if origin is not None:
        d["origin"] = origin
    return d


def test_two_timepoints_is_longitudinal(tmp_path):
    out, _ = check(tmp_path, sheet(["P", "P"], ["T1", "T2"], ["x", "x"]))
    assert out == "true"


def test_one_timepoint_per_patient_is_not(tmp_path):
    out, err = check(tmp_path, sheet(["P1", "P2"], ["Base", "Base"], ["x", "x"]))
    assert out == "false" and "no patient has two or more timepoints" in err


def test_timepoints_in_different_compartments_do_not_count(tmp_path):
    out, _ = check(tmp_path, sheet(["P", "P"], ["T1", "T2"], ["tumor", "blood"]))
    assert out == "false"


def test_missing_timepoint_column(tmp_path):
    out, err = check(tmp_path, dict(sample=["a", "b"], patient=["P", "P"]))
    assert out == "false" and "timepoint" in err


def test_all_empty_timepoints(tmp_path):
    out, _ = check(tmp_path, sheet(["P", "P"], [None, None], ["x", "x"]))
    assert out == "false"


def test_missing_origin_blocks_dynamics_but_not_plasticity(tmp_path):
    rows = sheet(["P", "P"], ["T1", "T2"])
    assert check(tmp_path, rows)[0] == "false"
    assert check(tmp_path, rows, "--origin-optional")[0] == "true"


@pytest.mark.parametrize("nb", NOTEBOOKS, ids=lambda p: p.name)
def test_dynamics_markers_are_balanced(nb):
    lines = nb.read_text().splitlines()
    state, spans = 0, 0
    for l in lines:
        if l.strip() == "<!-- dynamics:start -->":
            assert state == 0
            state, spans = 1, spans + 1
        elif l.strip() == "<!-- dynamics:end -->":
            assert state == 1
            state = 0
    assert state == 0 and spans >= 1


def test_stripping_leaves_later_sections_intact(tmp_path):
    """The render step's sed: drops the marked sections, keeps what follows."""
    src = (ROOT / "notebooks" / "template_discovery_brief.qmd").read_text()
    f = tmp_path / "nb.qmd"
    f.write_text(src)
    subprocess.run(["sed", "-i", "/<!-- dynamics:start -->/,/<!-- dynamics:end -->/d", str(f)], check=True)
    out = f.read_text()
    assert "Clonal Dynamics  {#sec-expansion}" not in out
    assert "clonal_dynamics_dir}/clonotypes.csv" not in out
    assert "# Similar TCR sequences within patients" in out and "# TCR Publicity" in out
    assert "if 'detailed_export_df' not in globals()" in out     # fallback stays
    assert out.count("```") % 2 == 0                              # no cell cut in half
