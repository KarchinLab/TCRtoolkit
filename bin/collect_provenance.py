#!/usr/bin/env python3
"""Write the three provenance files for a run (see modules/local/provenance.nf).

Called with the Nextflow workflow metadata and the resolved params, both as JSON.
Everything else is interrogated from the container this process is running in, so the
versions recorded are the ones that actually produced the results - not what env.yml
asked for. That distinction matters: env.yml pins some packages and leaves others to
resolve at image build time, so two runs of the same pipeline revision can differ.

No third-party imports: this has to work even when the thing that is broken is a
third-party import.
"""

import json
import re
import subprocess
import sys
from datetime import datetime, timezone

# Python packages worth naming in a methods section, in the order a reader meets them.
PY_PACKAGES = [
    "numpy", "pandas", "scipy", "scikit-learn", "matplotlib", "seaborn", "plotly",
    "kaleido", "pyarrow", "h5py", "biopython", "python-igraph", "faiss", "olga",
    "tcrdist3", "parasail", "Levenshtein", "fastcluster", "abydos", "upsetplot",
    "rpy2", "anndata", "scanpy", "conga",
]

# R packages likewise. Seurat and plotly decide what the single-cell and interactive
# figures can do, so their versions are not optional detail.
R_PACKAGES = [
    "Seurat", "SeuratObject", "data.table", "dplyr", "tidyr", "ggplot2", "plotly",
    "igraph", "pheatmap", "kableExtra", "reactable", "scales", "forcats", "svglite",
    "ComplexHeatmap", "UpSetR", "ggraph", "patchwork",
]


def run(cmd, timeout=120):
    """Return stdout of cmd, or None if it cannot be run."""
    try:
        out = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    except (OSError, subprocess.SubprocessError):
        return None
    if out.returncode != 0:
        return None
    return out.stdout.strip()


def python_versions():
    """Resolve installed versions via importlib.metadata, which sees pip and conda alike."""
    try:
        from importlib.metadata import PackageNotFoundError, version
    except ImportError:
        return {}
    found = {}
    for name in PY_PACKAGES:
        try:
            found[name] = version(name)
        except PackageNotFoundError:
            continue
        except Exception:
            continue
    return found


def r_versions():
    """One R process for all of them; R startup is slow enough to matter at 20 packages."""
    pkgs = ", ".join(f'"{p}"' for p in R_PACKAGES)
    script = (
        f"for (p in c({pkgs})) {{"
        "  v <- tryCatch(as.character(utils::packageVersion(p)), error = function(e) NA);"
        "  if (!is.na(v)) cat(p, v, sep = '\\t', fill = TRUE) }"
    )
    out = run(["Rscript", "--vanilla", "-e", script], timeout=300)
    if not out:
        return {}
    found = {}
    for line in out.splitlines():
        parts = line.strip().split("\t")
        if len(parts) == 2:
            found[parts[0]] = parts[1]
    return found


def tool_versions():
    """Command-line tools that are not a Python or R package."""
    found = {}

    py = run([sys.executable, "--version"])
    if py:
        found["python"] = py.replace("Python", "").strip()

    rv = run(["R", "--version"])
    if rv:
        m = re.search(r"R version (\S+)", rv)
        if m:
            found["R"] = m.group(1)

    q = run(["quarto", "--version"])
    if q:
        found["quarto"] = q.splitlines()[0].strip()

    j = run(["java", "-version"])
    if j is None:
        # java -version writes to stderr and some builds exit non-zero.
        try:
            out = subprocess.run(["java", "-version"], capture_output=True, text=True, timeout=60)
            j = (out.stderr or "") + (out.stdout or "")
        except (OSError, subprocess.SubprocessError):
            j = None
    if j:
        m = re.search(r'version "([^"]+)"', j)
        if m:
            found["java"] = m.group(1)

    return found


def yaml_escape(value):
    """Quote a scalar when YAML would otherwise read it as something else."""
    if value is None:
        return "null"
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, (int, float)):
        return str(value)
    text = str(value)
    if text == "":
        return '""'
    needs_quotes = (
        text[0] in "&*?|-<>=!%@`{}[]#,'\"" or
        ": " in text or text.endswith(":") or "\n" in text or
        text.lower() in {"true", "false", "null", "yes", "no", "on", "off", "~"} or
        re.fullmatch(r"-?\d+(\.\d+)?([eE][-+]?\d+)?", text) is not None
    )
    if needs_quotes:
        return '"' + text.replace("\\", "\\\\").replace('"', '\\"').replace("\n", "\\n") + '"'
    return text


def write_yaml(path, header, sections):
    """sections: list of (title or None, dict)."""
    lines = [f"# {line}" for line in header.splitlines()]
    lines.append("")
    for title, mapping in sections:
        if title is not None:
            lines.append(f"{title}:")
            indent = "  "
        else:
            indent = ""
        if not mapping:
            if title is not None:
                lines[-1] = f"{title}: {{}}"
            continue
        for key, value in mapping.items():
            lines.append(f"{indent}{yaml_escape(key)}: {yaml_escape(value)}")
        lines.append("")
    with open(path, "w", encoding="utf-8") as handle:
        handle.write("\n".join(lines).rstrip() + "\n")


def main():
    if len(sys.argv) != 3:
        sys.exit("usage: collect_provenance.py <workflow_meta.json> <params.json>")

    with open(sys.argv[1], encoding="utf-8") as handle:
        meta = json.load(handle)
    with open(sys.argv[2], encoding="utf-8") as handle:
        run_params = json.load(handle)

    write_yaml(
        "run_metadata.yml",
        "How this run was launched. Cite 'pipeline_revision' (or 'git_commit' when the\n"
        "revision is a mutable branch name) as the pipeline version: the container tag is\n"
        "mutable and does not identify the code.",
        [(None, dict(meta, recorded_at_utc=datetime.now(timezone.utc).isoformat(timespec="seconds")))],
    )

    write_yaml(
        "run_params.yml",
        "Every resolved parameter, including the defaults that were never typed on the\n"
        "command line. The thresholds a methods section has to state (QC filters, the\n"
        "TCRdist radius, the pseudobulk gate, consensus support) are all in here.",
        [(None, {k: run_params[k] for k in sorted(run_params)})],
    )

    py = python_versions()
    r = r_versions()
    tools = tool_versions()
    write_yaml(
        "software_versions.yml",
        "Versions interrogated from the running container, not from env.yml: unpinned\n"
        "transitive dependencies are resolved at image build time, so this is the only\n"
        "record of what actually ran. Absent packages are omitted rather than listed as\n"
        "unknown.",
        [("tools", tools), ("python_packages", py), ("r_packages", r)],
    )

    print(f"provenance: {len(tools)} tools, {len(py)} python packages, {len(r)} R packages")


if __name__ == "__main__":
    main()
