#!/usr/bin/env python3
"""Write each saved interactive figure's own data as a TSV, beside the figure.

Every report saves each interactive figure as <figures dir>/NNN_<title>.json - the built
plotly figure, which already carries the exact numbers that were plotted. This turns that
into NNN_<title>.tsv, one row per point, so a figure in a paper can be accompanied by its
source data without anyone having to re-run the pipeline or parse JSON.

The core tables under results/ remain the canonical source; these are per-figure extracts
of them, which is why they are written only with --write_figure_tables.

One row per (trace, point). Columns: trace, legendgroup, then whichever of x / y / z /
label / value / text / count the trace actually carries. A trace plotly stores in a
compact form (a heatmap's z matrix, a box's raw sample) is unrolled into long format.

Never fails the calling process: a figure it cannot read is reported and skipped.

usage: tcrtk_figure_tables.py <figures dir> [<figures dir> ...]
"""

import csv
import glob
import json
import os
import sys

# Keys that hold per-point data, in the order they should appear as columns.
POINT_KEYS = ["x", "y", "z", "labels", "values", "text", "hovertext", "customdata"]
RENAME = {"labels": "label", "values": "value", "hovertext": "hover"}


def _as_list(value):
    if value is None:
        return None
    if isinstance(value, dict):          # typed arrays: {"dtype": ..., "bdata": ...}
        return None
    if isinstance(value, (str, int, float, bool)):
        return [value]
    return list(value)


def _trace_rows(trace, index):
    """Long-format rows for one trace."""
    name = trace.get("name") or f"trace {index + 1}"
    group = trace.get("legendgroup") or ""
    ttype = trace.get("type") or "scatter"

    columns = {}
    for key in POINT_KEYS:
        values = _as_list(trace.get(key))
        if values is not None:
            columns[RENAME.get(key, key)] = values

    if not columns:
        return []

    # A heatmap's z is a matrix over (y, x); unroll it so one row is one cell.
    z = columns.get("z")
    if ttype in {"heatmap", "heatmapgl", "contour"} and z and isinstance(z[0], (list, tuple)):
        xs, ys = columns.get("x") or [], columns.get("y") or []
        rows = []
        for row_index, row in enumerate(z):
            for col_index, cell in enumerate(row):
                rows.append({
                    "trace": name, "legendgroup": group, "type": ttype,
                    "x": xs[col_index] if col_index < len(xs) else col_index,
                    "y": ys[row_index] if row_index < len(ys) else row_index,
                    "z": cell,
                })
        return rows

    length = max(len(v) for v in columns.values())
    rows = []
    for i in range(length):
        row = {"trace": name, "legendgroup": group, "type": ttype}
        for column, values in columns.items():
            if len(values) == 1 and length > 1:
                row[column] = values[0]        # a constant the trace carries once
            elif i < len(values):
                cell = values[i]
                row[column] = json.dumps(cell) if isinstance(cell, (list, dict)) else cell
        rows.append(row)
    return rows


def figure_rows(spec):
    data = spec.get("data") or spec.get("x", {}).get("data") or []
    rows = []
    for index, trace in enumerate(data):
        rows.extend(_trace_rows(trace, index))
    return rows


def main(dirs):
    dirs = [d for d in dirs if os.path.isdir(d)]
    if not dirs:
        print("[figure-tables] no figure directories to convert")
        return 0

    done = skipped = failed = 0
    for d in dirs:
        for path in sorted(glob.glob(os.path.join(d, "*.json"))):
            out_path = path[:-5] + ".tsv"
            if os.path.exists(out_path):
                continue
            try:
                with open(path, encoding="utf-8") as handle:
                    rows = figure_rows(json.load(handle))
                if not rows:
                    skipped += 1
                    continue
                columns = []
                for row in rows:
                    for key in row:
                        if key not in columns:
                            columns.append(key)
                with open(out_path, "w", newline="", encoding="utf-8") as handle:
                    writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t",
                                            extrasaction="ignore")
                    writer.writeheader()
                    writer.writerows(rows)
                done += 1
            except Exception as e:                 # one bad figure never stops the rest
                failed += 1
                print(f"[figure-tables] {os.path.basename(path)}: {type(e).__name__}: {e}")

    print(f"[figure-tables] {done} figure tables written"
          + (f", {skipped} figures carried no extractable points" if skipped else "")
          + (f", {failed} failed" if failed else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:] or ["figures"]))
