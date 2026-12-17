import pandas as pd

import tcr_tracking as tt

STEPS = ["input", "productive", "cdr3_length", "paired_only"]


def _write(d, name, df):
    df.to_csv(d / name, sep="," if name.endswith(".csv") else "\t", index=False)


def _attrition(d):
    rows = []
    # S1: 4 cells in, cdr3_length takes 1; S2: 2 cells in, nothing removed.
    for s, cells in (("S1", [4, 4, 3, 3]), ("S2", [2, 2, 2, 2])):
        prev = cells[0]
        for i, (st, c) in enumerate(zip(STEPS, cells), 1):
            rows.append(dict(sample=s, step_order=i, step=st, contigs=2 * c, cells=c,
                             contigs_removed=2 * (prev - c), cells_removed=prev - c,
                             pct_cells_remaining=100 * c / cells[0]))
            prev = c
    _write(d, "qc_filter_attrition.tsv", pd.DataFrame(rows))


def test_single_cell_counts_follow_each_step(tmp_path):
    _attrition(tmp_path)
    # S1 from the GEX export, split by phenotype; S2 a library without GEX.
    _write(tmp_path, "pseudobulk_cells.tsv", pd.DataFrame(dict(
        unit=["S1__CD4", "S1__CD8", "S2"], sample=["S1", "S1", "S2"], source=["gex", "gex", "vdj"],
        n_cells_tcr=[1, 1, 2], n_cells_no_trb=[0, 1, 0], n_cells_trb=[1, 0, 2],
        n_clones_trb=[1, 0, 1])))
    _write(tmp_path, "pseudobulk_qc_summary.csv", pd.DataFrame(dict(
        sample=["S1__CD4", "S2"], n_clones=[1, 1], n_cells=[1, 2], min_clones=[1, 25],
        min_cells=[1, 50], **{"pass": ["PASS", "FAIL"]})))

    out, att = tt.single_cell(str(tmp_path))
    r = out.set_index("sample")
    assert r.loc["S1", "vdj_input_cells"] == 4 and r.loc["S1", "vdj_qc_cells"] == 3
    assert r.loc["S1", "vdj_qc_main_filter"] == "cdr3_length"
    assert r.loc["S1", "cells_not_in_gex"] == 1          # 3 QC cells, 2 in the GEX export
    assert r.loc["S1", "cells_no_trb"] == 1
    assert r.loc["S1", "gate_units"] == 1 and r.loc["S1", "cells_analysed"] == 1
    assert r.loc["S2", "cells_not_in_gex"] == 0          # no GEX: nothing to match
    assert r.loc["S2", "gate_units_pass"] == 0 and r.loc["S2", "cells_analysed"] == 0
    assert r.loc["S2", "largest_loss_step"] == "pseudobulk_gate"
    assert r.loc["S1", "pct_cells_analysed"] == 25.0
    assert len(att) == 8


def test_bulk_counts_and_missing_samples(tmp_path):
    _write(tmp_path, "pre_filter_stats.csv", pd.DataFrame(dict(
        sample=["B1"], total_clones=[100], productive_clones=[80], nonproductive_clones=[20],
        missing_junction_clones=[5], analysed_clones=[78], total_count=[1000], analysed_count=[900])))
    out = tt.bulk(str(tmp_path))
    assert out.loc[0, "pct_clones_analysed"] == 78.0
    assert out.loc[0, "pct_count_analysed"] == 90.0

    ss = tmp_path / "ss.csv"
    pd.DataFrame(dict(sample=["B1", "B2"], patient=["P1", "P2"])).to_csv(ss, index=False)
    full = tt.add_meta(out, str(ss)).set_index("sample")
    assert "B2" in full.index and pd.isna(full.loc["B2", "input_clones"])


def test_bulk_stats_from_older_runs_still_work(tmp_path):
    _write(tmp_path, "pre_filter_stats.csv", pd.DataFrame(dict(
        sample=["B1"], total_clones=[10], productive_clones=[9], nonproductive_clones=[1])))
    out = tt.bulk(str(tmp_path))
    assert out.loc[0, "input_clones"] == 10 and "input_count" not in out.columns


def test_sample_info_removal_is_its_own_step(tmp_path):
    # S1 passes the QC gate but is removed by the sample information check; S2 is analysed.
    _write(tmp_path, "pseudobulk_cells.tsv", pd.DataFrame(dict(
        unit=["S1", "S2"], sample=["S1", "S2"], source=["vdj", "vdj"],
        n_cells_tcr=[60, 70], n_cells_no_trb=[0, 0], n_cells_trb=[60, 70], n_clones_trb=[30, 40])))
    _write(tmp_path, "pseudobulk_qc_summary.csv", pd.DataFrame(dict(
        sample=["S1", "S2"], n_clones=[30, 40], n_cells=[60, 70], min_clones=[25, 25],
        min_cells=[50, 50], **{"pass": ["PASS", "PASS"]})))
    _write(tmp_path, "sample_inclusion_summary.csv", pd.DataFrame(dict(
        sample=["S1", "S2"], status=["REMOVED", "INCLUDED"],
        removed_at=["Sample information check (after pseudobulk QC)", ""],
        reason=["Missing timepoint in the sample sheet", ""])))
    out, _ = tt.single_cell(str(tmp_path))
    out = out.set_index("sample")
    assert out.loc["S1", "gate_units_pass"] == 1
    assert out.loc["S1", "cells_analysed"] == 0
    assert out.loc["S1", "largest_loss_step"] == "sample_info_check"
    assert out.loc["S1", "removed_at"] == "Sample information check (after pseudobulk QC)"
    assert out.loc["S2", "cells_analysed"] == 70
    assert pd.isna(out.loc["S2", "removed_at"])
    assert "cells_gate_pass" not in out.columns
