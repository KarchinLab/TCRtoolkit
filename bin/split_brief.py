#!/usr/bin/env python3
"""
Split the flattened Discovery Brief (notebook_to_markdown.py output) into one file per
section, so the Master Summary can place each section under the pipeline step that produced
it rather than include the Brief as one block.

Writes, in <out dir>, ALWAYS all of these (empty when the Brief has no such section, so the
Master Summary's static {{< include >}}s never fail):

  _brief_intro.md        everything before the first section (plotly.js loader, sample notes)
  _brief_clonality.md    TCR Clonality                       (SAMPLE / REPERTOIRE_METRICS)
  _brief_overlap.md      TCR Overlap                         (COMPARE)
  _brief_persistence.md  Persistent and Unique Clones        (COMPARE)
  _brief_dynamics.md     Clonal Dynamics                     (CLONAL_DYNAMICS)
  _brief_tcrdist.md      Similar TCR sequences (TCRdist3)    (SAMPLE: TCRDIST3)
  _brief_vdjdb.md        VDJdb specificity                   (SAMPLE: VDJDB)
  _brief_publicity.md    TCR Publicity                       (COMPARE: sharing)
  _brief_phenotype.md    TCR sequence to phenotype           (TCRPHENO)
  _brief_other.md        any section not recognised above

Headings are found only outside fenced blocks (printed text and raw HTML are fenced by the
flattener), and every heading is demoted one level so a Brief section nests under the Master
Summary's step heading. Anchors ({#sec-...}) are kept.

usage: split_brief.py <brief.md> <out dir>
"""
import os
import re
import sys

SECTIONS = [  # (key, pattern on the heading text) - first match wins
    ("persistence", r"#sec-upset|persistent"),
    ("dynamics", r"#sec-expansion|clonal dynamics"),
    ("tcrdist", r"#sec-tcrdist|similar tcr"),
    ("vdjdb", r"#sec-vdjdb|vdjdb"),
    ("publicity", r"#sec-sharing|publicity"),
    ("phenotype", r"phenotype"),
    ("clonality", r"clonality"),
    ("overlap", r"overlap"),
]
KEYS = ["intro"] + [k for k, _ in SECTIONS] + ["other"]
FENCE = re.compile(r"^(`{3,}|~{3,})")


def key_for(heading):
    h = heading.lower()
    for k, pat in SECTIONS:
        if re.search(pat, h):
            return k
    return "other"


def main(src, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    parts = {k: [] for k in KEYS}
    cur = "intro"
    fence = None
    with open(src) as fh:
        for line in fh:
            m = FENCE.match(line)
            if fence is None and m:
                fence = m.group(1)
            elif fence is not None and line.strip() == fence:
                fence = None
            elif fence is None and re.match(r"^# \S", line):
                cur = key_for(line)
                if parts[cur]:                       # a 2nd section of the same kind: keep both
                    parts[cur].append("\n")
            if fence is None and re.match(r"^#{1,5} \S", line):
                line = "#" + line                    # nest under the Master Summary's step
            parts[cur].append(line)
    for k in KEYS:
        with open(os.path.join(out_dir, f"_brief_{k}.md"), "w") as fh:
            fh.write("".join(parts[k]))
    found = [k for k in KEYS if k != "intro" and any(s.strip() for s in parts[k])]
    print(f"[brief] sections found: {', '.join(found) or 'none'}")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
