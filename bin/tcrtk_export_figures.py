#!/usr/bin/env python3
"""
Static (publication) copies of the interactive figures a report saved.

Every report writes each interactive figure to <figures dir>/NNN_<title>.json (the plotly
figure) next to its .html. This writes NNN_<title>.svg (vector, editable text) and
NNN_<title>.png (3x, ~300 dpi at journal column widths) beside them, using plotly's kaleido
exporter. Figures that already have an .svg are skipped, so it is safe to run twice.

Never fails the calling process: without plotly or kaleido it prints one line saying so and
exits 0, leaving the .html/.json files (they can be converted later with this same script on
any machine that has `pip install plotly kaleido`).

usage: tcrtk_export_figures.py <figures dir> [<figures dir> ...]
"""
import glob
import json
import os
import sys


def _write_log(d, lines):
    """Leave the outcome beside the figures. Every caller runs this with `|| true`, so a
    silent skip is indistinguishable from success once the results are published - which
    is how the Master Summary shipped seven .json figures and no SVG/PNG with nothing in
    the result set to say why."""
    if not os.path.isdir(d):
        return
    try:
        with open(os.path.join(d, "_static_export.log"), "w") as handle:
            handle.write("\n".join(lines) + "\n")
    except OSError:
        pass


def main(dirs):
    missing = [d for d in dirs if not os.path.isdir(d)]
    dirs = [d for d in dirs if os.path.isdir(d)]
    for d in missing:
        print(f"[figures] no such directory, nothing to convert: {d}")
    if not dirs:
        print("[figures] static export: no figure directories to convert")
        return 0

    try:
        import plotly.io as pio
        import importlib.util
        if importlib.util.find_spec("kaleido") is None:
            raise ImportError("kaleido")
    except ImportError as e:
        note = (f"[figures] static SVG/PNG export skipped: {e} is not installed in this "
                f"container (interactive .html and .json copies were saved). Convert them "
                f"later on any machine with `pip install plotly kaleido`:\n"
                f"  tcrtk_export_figures.py <this directory>")
        print(note)
        for d in dirs:
            _write_log(d, [note])
        return 0

    total_done = total_failed = 0
    for d in dirs:
        done = failed = 0
        errors = []
        for js in sorted(glob.glob(os.path.join(d, "*.json"))):
            base = js[:-5]
            if os.path.exists(base + ".svg"):
                continue
            try:
                with open(js) as f:
                    spec = json.load(f)
                fig = pio.from_json(json.dumps(spec), skip_invalid=True)
                w = fig.layout.width or 1000
                h = fig.layout.height or 600
                fig.write_image(base + ".svg", width=w, height=h, scale=1)
                fig.write_image(base + ".png", width=w, height=h, scale=3)
                done += 1
            except Exception as e:                     # one bad figure never stops the rest
                failed += 1
                errors.append(f"  {os.path.basename(js)}: {type(e).__name__}: {e}")
                print(f"[figures] {os.path.basename(js)}: {e}")
        total_done += done
        total_failed += failed
        _write_log(d, [f"[figures] {d}: {done} figures written as SVG + PNG"
                       + (f", {failed} failed" if failed else "")] + errors)

    print(f"[figures] static export: {total_done} figures written as SVG + PNG"
          + (f", {total_failed} failed" if total_failed else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:] or ["figures"]))
