"""Libraries without GEX on the VDJ+GEX route: vdj_to_bulk.py --exclude-samples and
merge_cell_exports.py. Run with: pytest bin/test_mixed_gex_libraries.py"""
import os
import subprocess
import sys

import pandas as pd
import pytest

BIN = os.path.dirname(os.path.abspath(__file__))


def contigs():
    rows = []
    # S1 (has GEX) and S2 (no GEX): two cells each, paired alpha/beta; S2's second cell beta-only.
    for sample, cells in (("S1", [("AAA-1", "CAVA", "CASSA"), ("CCC-1", "CAVC", "CASSC")]),
                          ("S2", [("AAA-1", "CAVX", "CASSX"), ("GGG-1", None, "CASSY")])):
        for bc, a, b in cells:
            if a:
                rows.append(dict(sample=sample, barcode=bc, chain="TRA", cdr3=a, v_gene="TRAV1-2", j_gene="TRAJ33"))
            rows.append(dict(sample=sample, barcode=bc, chain="TRB", cdr3=b, v_gene="TRBV20-1", j_gene="TRBJ2-7"))
    return pd.DataFrame(rows)


def run(cmd, cwd):
    r = subprocess.run([sys.executable] + cmd, cwd=cwd, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr + r.stdout
    return r.stdout


@pytest.fixture
def work(tmp_path):
    contigs().to_csv(tmp_path / "contigs_after_qc.tsv", sep="\t", index=False)
    pd.DataFrame({"sample": ["S1", "S2"], "patient_id": ["P1", "P1"], "timepoint": ["0", "30"],
                  "origin": ["Tumor", "PBMC"]}).to_csv(tmp_path / "sheet.csv", index=False)
    # GEX export: only S1's cells are in the object.
    pd.DataFrame({"cell_id": ["S1_AAA-1", "S1_CCC-1"], "sample": ["S1", "S1"], "patient": ["P1", "P1"],
                  "annot": ["CD8 Teff", "Treg"], "CTaa": ["A:CAVA|B:CASSA", "A:CAVC|B:CASSC"],
                  "clone_id": ["A:CAVA|B:CASSA", "A:CAVC|B:CASSC"], "UMAP_1": ["0.1", "0.2"]}
                 ).to_csv(tmp_path / "gex_export.tsv", sep="\t", index=False)
    return tmp_path


def test_exclude_keeps_only_libraries_without_gex(work):
    run([f"{BIN}/vdj_to_bulk.py", "contigs_after_qc.tsv", "sample", "--sample-sheet", "sheet.csv",
         "--exclude-samples", "gex_export.tsv", "--cells-export"], work)
    ss = pd.read_csv(work / "synthetic_samplesheet.csv", dtype=str)
    assert ss["sample"].tolist() == ["S2"]
    assert ss["patient_id"].tolist() == ["P1"]
    assert os.listdir(work / "bulk_samples") == ["S2_bulk.tsv"]
    pc = pd.read_csv(work / "paired_clones.tsv", sep="\t")
    assert set(pc["sample"]) == {"S2"}
    assert set(pc["clone_id"]) == {"A:CAVX|B:CASSX", "B:CASSY"}
    cells = pd.read_csv(work / "vdj_cells_export.tsv", sep="\t", dtype=str, keep_default_na=False)
    assert sorted(cells["cell_id"]) == ["S2_AAA-1", "S2_GGG-1"]
    assert set(cells["has_gex"]) == {"FALSE"} and set(cells["annot"]) == {""}
    assert set(cells["patient"]) == {"P1"} and set(cells["timepoint"]) == {"30"}
    assert cells.set_index("cell_id").loc["S2_GGG-1", "paired_tcr"] == "FALSE"


def test_every_library_with_gex_gives_empty_outputs(work):
    pd.DataFrame({"sample": ["S1", "S2"]}).to_csv(work / "all_gex.tsv", sep="\t", index=False)
    run([f"{BIN}/vdj_to_bulk.py", "contigs_after_qc.tsv", "sample",
         "--exclude-samples", "all_gex.tsv", "--cells-export"], work)
    assert pd.read_csv(work / "synthetic_samplesheet.csv").empty
    assert os.listdir(work / "bulk_samples") == []
    assert pd.read_csv(work / "paired_clones.tsv", sep="\t").empty
    assert pd.read_csv(work / "vdj_cells_export.tsv", sep="\t").empty


def test_without_exclude_is_unchanged(work):
    run([f"{BIN}/vdj_to_bulk.py", "contigs_after_qc.tsv", "sample", "--sample-sheet", "sheet.csv"], work)
    ss = pd.read_csv(work / "synthetic_samplesheet.csv", dtype=str)
    assert sorted(ss["sample"]) == ["S1", "S2"]
    assert not (work / "vdj_cells_export.tsv").exists()


def test_merge_stacks_gex_and_vdj_only_cells(work):
    run([f"{BIN}/vdj_to_bulk.py", "contigs_after_qc.tsv", "sample", "--sample-sheet", "sheet.csv",
         "--exclude-samples", "gex_export.tsv", "--cells-export"], work)
    run([f"{BIN}/merge_cell_exports.py", "gex_export.tsv", "vdj_cells_export.tsv", "--out", "merged.tsv"], work)
    m = pd.read_csv(work / "merged.tsv", sep="\t", dtype=str, keep_default_na=False)
    assert len(m) == 4 and m["cell_id"].is_unique
    assert m.set_index("cell_id")["has_gex"].to_dict() == {
        "S1_AAA-1": "TRUE", "S1_CCC-1": "TRUE", "S2_AAA-1": "FALSE", "S2_GGG-1": "FALSE"}
    # GEX columns first, VDJ-only cells have no cell state or embedding.
    assert list(m.columns[:3]) == ["cell_id", "sample", "patient"]
    vdj = m[m["has_gex"] == "FALSE"]
    assert set(vdj["annot"]) == {""} and set(vdj["UMAP_1"]) == {""}


def test_merge_without_vdj_only_cells(work):
    run([f"{BIN}/merge_cell_exports.py", "gex_export.tsv", "--out", "merged.tsv"], work)
    m = pd.read_csv(work / "merged.tsv", sep="\t", dtype=str)
    assert len(m) == 2 and set(m["has_gex"]) == {"TRUE"}
