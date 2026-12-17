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


def main(dirs):
    try:
        import plotly.io as pio
        import importlib.util
        if importlib.util.find_spec("kaleido") is None:
            raise ImportError("kaleido")
    except ImportError as e:
        print(f"[figures] static SVG/PNG export skipped: {e} is not installed in this container "
              f"(interactive .html and .json copies were saved)")
        return 0

    done = failed = 0
    for d in dirs:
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
                print(f"[figures] {os.path.basename(js)}: {e}")
    print(f"[figures] static export: {done} figures written as SVG + PNG"
          + (f", {failed} failed" if failed else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:] or ["figures"]))
