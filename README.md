# TCRtoolkit: A T Cell Repertoire Analysis Platform

![TCRtoolkit-banner](./assets/images/TCRtoolkit-banner.png)

Thanks for checking out `TCRtoolkit`, the platform for T Cell Repertoire analysis! `TCRtoolkit` is wrapped in Nextflow, written in python, and uses Docker to manage dependencies.

<p align="center">
    <img src="assets/metro/tcrtoolkit_metro.png" alt="TCRtoolkit pipeline diagram"/>
</p>

We support two modalities:

- **Bulk TCR sequencing** in AIRR or Adaptive Biotechnologies format (`--mode bulk`, the default).
- **Single-cell TCR sequencing** from Cell Ranger VDJ output (`--mode singlecell`), optionally with an annotated gene-expression (GEX) Seurat object. Cells are pooled into per-sample pseudobulk repertoires that run through the same analysis engine as bulk data, and the GEX object adds cell-state analyses (CoNGA, TCRi, cell states of clones).

##  Requirements

1. Nextflow

Nextflow can be used on any POSIX-compatible system (Linux, OS X, WSL). It requires Bash 3.2 (or later) and Java 11 (or later, up to 18) to be installed.

```bash
wget -qO- https://get.nextflow.io | bash
chmod +x nextflow
```

The nextflow executable is now available to run on the command line. The executable can be moved to a directory in your $PATH variable so you can run it from any directory.

2. Docker

`TCRtoolkit` runs in Docker containers available at [GHCR](https://github.com/KarchinLab/TCRtoolkit/pkgs/container/tcrtoolkit) (`--container`, default `ghcr.io/karchinlab/tcrtoolkit:main`). Cell-level single-cell steps use a second image (`--sc_container`, default `syedsazaidi/scratch-tcr:latest`). Depending on what operating system you are running (Linux, MacOS, WSL), please refer to the [Docker documentation](https://docs.docker.com/engine/install/) for installation instructions.

On HPC systems without Docker, the same images run under Singularity/Apptainer: pass a config with `-c` that sets `docker.enabled = false` and `singularity.enabled = true` (plus your executor settings).

## Quick Start

Below is a minimal example of how to run the pipeline. The `minimal-example` dataset provided is a small subset of the dataset from this manuscript by [Tumeh and Ribas et al. (2014)](https://www.nature.com/articles/nature13954). Note that the results are simply for demonstration purposes and are not intended for biological interpretation.

Supply non-default parameters in `params.yml` rather than on the command line, so that number- and boolean-type parameters are not read as strings (see [Nextflow strict syntax](https://docs.seqera.io/nextflow/strict-syntax#using-legacy-parameter-declarations)).

```bash
nextflow run KarchinLab/TCRtoolkit \
    -params-file params.yml
```

A minimal bulk `params.yml` (the repository's `params.yml` runs the `minimal-example` data):

```yaml
samplesheet: "tests/test_data/minimal-example/samplesheet.csv"
input_format: "adaptive"
outdir: "out"
run_patient: true        # sample and compare run by default
```

A single-cell run (see `params_singlecell.yml` for a commented template):

```yaml
mode: singlecell
input_vdj_contigs: "cellranger/*/outs"        # Cell Ranger VDJ outputs
sample_sheet: "sc_samplesheet.csv"
input_annotated_object: "annotated_tcells.rds" # optional: enables the GEX analyses
outdir: "out_singlecell"
```
> [!IMPORTANT]
> If having an error similar to `qemu: uncaught target signal 11 (Segmentation fault) - core dumped` (observed on Mac OS Tahoe i.e. `26.5.1`), rebuild the Docker container locally, using the provided Dockerfile, and use that in the params, e.g. `--container <my image>`. It features arch selectors to pick the right `quarto` installation.

## Inputs

### Bulk (`--mode bulk`, default)

`--samplesheet` is a CSV with one row per sample:

| Column | Required | Description |
|---|---|---|
| `sample` | yes | Sample ID |
| `file` | yes | Path or URL to the sample's TCR table |
| `patient` | for `run_patient` | Patient ID; groups samples for patient-level clustering and per-patient report tabs |
| `timepoint`, `origin` | recommended | Timepoint and compartment (e.g. `tumor`, `blood`/`PBMC`, or any other tissue or body fluid), used by clonal dynamics, the compartment comparison and the reports. Figures that put several patients on one axis also use `timepoint`, so its values should be comparable across patients (e.g. binned study days `0`, `15`, `30`); another column can be chosen with `--cohort_time_col` |
| `alias` | optional | Short label shown in the reports instead of the sample ID |

`--input_format` sets the format of the TCR tables:

| Format | Description |
|---|---|
| `airr` | AIRR-compliant tab-separated files (default) |
| `adaptive` | Adaptive Biotechnologies output files |

### Single-cell (`--mode singlecell`)

| Parameter | Description |
|---|---|
| `--input_vdj_contigs` | Cell Ranger VDJ outputs (`filtered_contig_annotations.csv`, `clonotypes.csv`), e.g. `cellranger/*/outs` |
| `--sample_sheet` | CSV with `sample` and `path` (the sample's Cell Ranger folder), plus optional `patient_id`, `timepoint`, `origin`, `alias` and any extra metadata columns. Note: a different parameter from the bulk `--samplesheet` |
| `--input_annotated_object` | Optional annotated GEX Seurat object (RDS). With it, the run takes the **VDJ+GEX route** (CoNGA, TCRi, cell-state analyses); without it, the **VDJ-only route**. It may cover only some libraries (see below) |

Cells are pooled per sample into pseudobulk repertoires (`--pseudobulk_by_phenotype` pools per sample and cell type instead); units with too few clones or cells (`--pseudobulk_qc_min_clones`, `--pseudobulk_qc_min_cells`) are dropped or stop the run (`--pseudobulk_qc_mode`). Timepoints are ordered numerically or alphabetically unless `--timepoint_order` gives the order (e.g. `"d0,d14,d28"`).

**Libraries without GEX in a VDJ+GEX run.** The GEX object does not need to cover every library in `--sample_sheet`; for example, tumour libraries may have GEX while blood libraries have only VDJ. The object's sample names (`orig.ident`) must match the sample sheet's `sample` for the libraries it covers. Each library gets the analyses its data allow:

| Library | TCR repertoire built from | TCR-only analyses (generation probability, sharing, selection test, GIANA / GLIPH2 / TCRdist3, consensus clusters, clonal dynamics, compartments, results tables) | GEX analyses (cell states, CoNGA, TCRi, plasticity, marker expression) |
|---|---|---|---|
| Has cells in the GEX object | its T cells in the object (`SC_TO_CDR3`) | yes | yes |
| No cells in the GEX object | all its VDJ cells (`VDJ_TO_BULK`) | yes | no |

The report samplesheet gets a `has_gex` column (`yes` / `no`). In the consensus clustering, cells without GEX carry their TCR clusters but no cell state, so they are left out of every per-cell-state summary. `bridge/merge_cell_exports/cluster_export_cells.tsv` lists every cell with a `has_gex` flag. Within a library that has GEX, only the cells found in the object enter the analysis, as before.

## Workflow Levels

Bulk runs are split into analysis stages, each switched on or off with its own flag:

| Flag | Default | Stage |
|---|---|---|
| `run_sample` | `true` | Per-sample QC and repertoire statistics |
| `run_compare` | `true` | Cross-sample repertoire comparison, overlap and clonal dynamics (clonal dynamics and clonal plasticity are skipped, and their report sections left out, when no patient has two or more timepoints in the same compartment) |
| `run_patient` | `false` | Patient-level clonotype clustering: GIANA, GLIPH2 (`--use_gliph2`) and TCRdist3, each over all of a patient's samples (needs a `patient` column) |
| `run_convert` | `false` | Convert Adaptive tables to AIRR (`--input_format adaptive`) |

Single-cell runs always run all three analysis stages (sample, patient and compare).

## HTML Reports
 
After the pipeline finishes, `TCRtoolkit` generates interactive HTML reports using [Quarto](https://quarto.org/) (disable with `--run_reports false`). Report notebooks are rendered automatically depending on which stages ran:
 
| Notebook | Rendered when | Description |
|---|---|---|
| `template_qc.qmd` (**QC & Run Info**) | sample | Run overview, TCR tracking (where each sample's TCRs are lost between input and analysis, and per VDJ QC filter), sample statistics, diversity, overlap, productivity (computed before QC filtering), CDR3 length, richness and depth, V-gene PCA and outliers; chain-level checks show TRA and TRB for single-cell data and TRB for bulk. Single-cell runs add VDJ QC, chain pairing, receptor-to-GEX matching and the pseudobulk gate |
| `template_details_sample.qmd` | sample | Per-sample repertoire composition, V/J gene usage (TRA and TRB for single-cell, TRB for bulk), generation probability and VDJdb; single-cell runs add clone rank abundance, cell states of clones, CoNGA and TCRi |
| `template_details_compare.qmd` | sample + compare | Clonal dynamics (with the phenotypic fate of persistent clones, blood vs tissue and individual clone tracking for single-cell data, clone sizes over time for bulk), TCR sharing and generation probability, repertoire overlap |
| `template_details_patient.qmd` | sample + patient | TCR sequence clustering: GIANA, GLIPH2 (`--use_gliph2`) and TCRdist3 (clusters and within-sample distance distributions), their comparison, and the consensus clusters; single-cell runs add clustering coverage by cell state and the consensus clusters' samples, cell states, CoNGA and TCRi |
| `Master_Summary_Report.qmd` (**Master Summary**) | clonotype clustering ran (`--run_master_summary`) | Highest-impact repertoire findings (the Discovery Brief), the top clones tracked over time per patient, consensus clustering (all routes) and, with a GEX object, the cell-state analyses: expansion and clonal dynamics by cell state, CoNGA, TCRi, T-cell integration; then two additional sections: clonotype flows between sample compartments (e.g. tumour and blood) and clones shared with reference studies (only with `--run_reference_match true`) |

Each report is published to its own folder under `<outdir>/report/`:

```
<outdir>/report/
├── template_qc/template_qc.html
├── template_details_sample/template_details_sample.html
├── template_details_compare/template_details_compare.html
├── template_details_patient/template_details_patient.html
└── master_summary/
    ├── Master_Summary_Report.html
    ├── Master_Summary_Report/tables/   # TSV of every table in the report
    ├── Master_Summary_Report/figures/  # every figure, saved (see below)
    └── SC_GEX_Report.html              # VDJ+GEX route only: the GEX section on its own
```

### The Master Summary walkthrough

The Master Summary opens with one section per pipeline step, **in the order the steps ran** —
VDJ QC, TCR–GEX integration, the pseudobulk gate, per-sample repertoire, repertoire metrics,
sequence clustering, comparison, CoNGA, consensus clustering, TCRi — so reading it in order is
also the audit trail from raw contigs to the findings. Each section gives:

- **What this step did**, in plain English.
- **Its headline numbers**, read from that step's own tables.
- **How to read it**: what the numbers mean, the ranges to expect, and the traps
  (a clonality that rose only because the sample is small, an innate-like population
  masquerading as a CoNGA hit, a library-pairing failure that looks like poor matching).
- **Where to find this step's output**: the report, tables and figures that hold it in full.

The Discovery Brief's sections are split up and placed under the step that produced them, so
the clonality findings sit with the per-sample step, clonal dynamics with the comparison step,
and so on. A step that did not run on this route says so, and why, instead of rendering blank.

### Every figure is saved

Every figure a report displays is also written to a `figures/` folder beside that report, in
the order it appears:

| File | What it is |
|---|---|
| `NNN_<title>.html` | The interactive figure on its own, ready to open or embed |
| `NNN_<title>.json` | The figure's data and layout, for re-plotting or later export |
| `NNN_<title>.svg` / `.png` | Publication files — vector with editable text, and 300 dpi raster |
| `index.tsv` | Every figure in report order, with its title and files |
| `_environment.txt` | What this container could do — the package versions behind any missing SVG or static figure |

Static plots (ggplot, ComplexHeatmap, matplotlib) always get their SVG and PNG. For the
interactive figures the SVG/PNG step needs the `kaleido` exporter in the container: it is in
`env.yml`, so the main container has it, and a container without it simply skips that step
and leaves the `.html` and `.json` behind. Those convert at any time, on any machine with
`plotly` and `kaleido` installed:

```bash
bin/tcrtk_export_figures.py <outdir>/report/template_qc/figures
```

Inside a report, the camera button on any figure downloads it as an SVG.

### Interactive figures and the container

Figures built with `plot_ly()` (VDJ QC, the Master Summary, every notebook report) are
interactive everywhere. The four Seurat-based reports — T-cell integration, CoNGA, TCRi and
consensus clustering — draw **ggplots**, because `ggplotly()` is broken in the single-cell
image as shipped: it pairs `plotly` 4.10.4 with `ggplot2` 4.x, and every call fails with
`subscript out of bounds`.

Bumping R `plotly` to **>= 4.11** in that image fixes it. Nothing else has to change: the
pipeline probes `ggplotly()` once per report and, when it works, draws single-panel ggplots
interactively from then on. Faceted plots and `patchwork` compositions stay static either way,
since they convert poorly. Set `TCRTK_INTERACTIVE_GGPLOT=0` to keep every ggplot static.

The same image also has no Python `plotly`/`kaleido`, which is what the SVG/PNG export of
interactive figures needs; adding them there gives those reports publication files too.

All figures share one publication style — a colour-blind-checked categorical palette, a single
sequential ramp for magnitudes, Arial, thin axis lines with outside ticks and a light grid —
set centrally in `bin/tcrtk_figures.R` (R reports) and `notebooks/_report_theme.qmd` (Python
reports). It fills in only what a figure does not set for itself, so a figure keeps its own
deliberate choices.

 
### Conditional Report Sections
 
Certain sub-reports are automatically appended based on input and workflow options:
 
- TCRpheno (phenotype predicted from the TCR β sequence) runs on bulk data and the single-cell VDJ-only route, and its section is added to the Discovery Brief (in the Master Summary). It is skipped on the single-cell VDJ+GEX route, where the GEX object gives each cell's measured phenotype.
- The TCRdist3 distance plots (Patient details) read each sample's block of its patient's TCRdist3 matrix, so they need the patient stage (`run_patient: true` on bulk; always on for single-cell).
- `run_sample` and `run_patient` → renders `template_details_patient.qmd` (patient-level clonotype analysis)
- `--use_gliph2` (default `true`) → includes GLIPH2 clustering in the patient details report; set it to `false` to skip GLIPH2
- `--mode singlecell` → the same notebooks are rendered, each with a single-cell section (`notebooks/_sc_*.qmd`): VDJ / GEX-matching QC, cell states of clones with CoNGA and TCRi, the phenotypic fate of persistent clones, blood vs tissue and clone tracking (inside Clonal dynamics), and cell-level consensus clusters with clustering coverage by cell state. On bulk data the compare report gets the clone-size counterpart (`notebooks/_bulk_details_compare.qmd`). The report samplesheet is built from `--sample_sheet` (`patient_id`, `timepoint`, `origin`/`tissue` columns).

### Repertoire metrics (both modalities)

Diversity, clone-size bins, overlap and clone sharing are computed once, by `REPERTOIRE_METRICS` (`bin/repertoire_metrics.py`) in the `sample` stage, and every report notebook and the Master Summary reads its tables:

| Output | Contents |
|---|---|
| `sample/sample_stats.csv` | Per-sample stats with diversity: `num_clones`, `num_TCRs`, `clonality`, `simpson_index[_corrected]`, `shannon_entropy`, `inverse_simpson`, `gini_coefficient`, `hill_q0`–`hill_q2`, `clone_unit` |
| `repertoire/diversity_by_group.tsv` | The same metrics on clones pooled per patient / condition / timepoint / origin |
| `repertoire/clone_size_bins.tsv` | Clones and TCRs per frequency bin (`--clone_bin_breaks`, `--clone_bin_labels`) |
| `repertoire/overlap_samples.tsv` | Every sample pair: shared clones, Jaccard, Sørensen, Morisita-Horn (within-patient pairs included) |
| `repertoire/overlap_patients.tsv` | Every patient pair (clones pooled per patient): shared clones, Jaccard |
| `repertoire/clone_sharing.tsv` | Per clone: samples, patients, conditions and timepoints it occurs in |
| `repertoire/repertoire_summary.tsv` | Cohort rollup |

The clone unit depends on the modality: bulk counts TRB clonotypes (reads/templates), and single-cell counts paired clones (`A:<CDR3a>|B:<CDR3b>`, cells), taken from `paired_clones.tsv` written by the route's bridge (`SC_TO_CDR3` or `VDJ_TO_BULK`), which define the clone identically. The public-clone analysis in `tcrsharing` uses TRB CDR3 because generation probability (OLGA) is defined per CDR3.

### Selection test: sharing beyond chance (both modalities)

Some CDR3β sequences are shared by many people simply because recombination makes them easily (high generation probability, P_gen). `SELECTION_TEST` (compare stage, on by default) asks, for every clonotype found in two or more subjects, whether it is shared by **more subjects than its P_gen predicts**, which points to selection by a common antigen. The null model is calibrated on a fixed set of sequences drawn from the OLGA human TRB model, shipped with the pipeline (`assets/olga/anchors_human_trb.tsv.gz`, rebuilt by `assets/olga/make_anchors.py`). Results appear in the compare report.

- Subjects are the samplesheet's `patient` column; with fewer than `--selection_min_subjects` (default 3) the test reports itself as skipped.
- Candidates are called at `--selection_fdr` (default 0.05). Turn the test off with `--run_selection_test false`.

| Output | Contents |
|---|---|
| `selection/selection_test.tsv` | Clonotypes in ≥ 2 subjects: observed and expected sharing, P_gen, p- and q-value, call |
| `selection/selection_summary.tsv` | Run-level summary (metric / value) |
| `selection/selection_calibration.tsv` | The fitted calibration curve of the null |

### VDJdb matching

Clonotypes are matched to known antigen-specific receptors in VDJdb in the sample stage. The default is strict: exact CDR3β and the same V gene (`--vdjdb_search_scope 0,0,0`, `--vdjdb_v_match true`), because fuzzy matching without V agreement annotates about 65% of a healthy repertoire. Loosen it only if you accept many more false matches.

### Compartments, e.g. tumour and blood (both modalities)

`COMPARTMENT_OVERLAP` (part of the compare stage) compares the clonotypes of each patient's compartments, named by the samplesheet column `--compartment_col` (default `origin`). Any compartment labels can be compared (tumour, blood, lymph node, CSF, other body fluids); common ones are harmonised (`PBMC`/`blood` to `Blood`, `tumor`/`TIL` to `Tumor`) and the rest are used as given. Clone counts are pooled per compartment over all of the patient's samples, and again per `--cohort_time_col` value where the patient was sampled in several compartments at the same time. The Master Summary draws them, in an additional section, as per-patient flow diagrams (clones shared with blood highlighted) with an overlap table. Without a compartment column, or with no patient sampled in two compartments, the tables are header-only and the report section says why.

| Output | Contents |
|---|---|
| `compartment/compartment_overlap_summary.tsv` | Per patient, stratum (`all` or a time value) and compartment pair: samples, clones, shared clones, fraction of each compartment's clones and repertoire (summed frequency) in shared clones, Jaccard, Morisita-Horn |
| `compartment/compartment_flow.tsv` | Per-compartment frequencies of the clones drawn in the flow diagrams (top `--compartment_top_n` per compartment) plus an `Other` remainder |
| `compartment/compartment_shared_clones.tsv` | Every clone found in two or more compartments of a patient, with its frequency in each |
| `compartment/compartment_samples.tsv` | Per sample: patient, harmonised compartment, timepoint and cohort time |
| `compartment/compartment_overlap_status.txt` | `ok`, or why the comparison was skipped |

**How to use it.** Nothing needs switching on: add a compartment column to the samplesheet, with the same patient sampled in at least two compartments. For example, a GBM cohort with CSF and blood:

```csv
sample,file,patient,timepoint,origin
P01_d0_CSF,data/P01_d0_CSF.tsv,P01,0,CSF
P01_d0_PB,data/P01_d0_PB.tsv,P01,0,PBMC
P01_d30_CSF,data/P01_d30_CSF.tsv,P01,30,CSF
P01_d30_PB,data/P01_d30_PB.tsv,P01,30,PBMC
```

```yaml
compartment_col: "origin"              # default; set it if your column has another name
compartment_match_key: "junction_aa,v_call"
run_master_summary: true               # the flow diagrams are drawn in the Master Summary
```

The tables are written whenever the compare stage runs. The Master Summary section, however, needs the Master Summary itself, which on bulk data runs only when clonotype clustering runs (`run_compare` plus `run_sample` and/or `run_patient`).

> [!IMPORTANT]
> **Sampling depth affects the overlap numbers.** CSF samples usually hold far fewer clones than blood, so the fraction of clones shared and the Jaccard index mostly reflect that difference in size. Morisita-Horn and the fraction of repertoire shared weight clones by frequency and are the more reliable measures for comparisons such as CSF vs blood.

### Cross-study reference comparison (optional, both modalities)

This step is **off by default**. Turn it on with `--run_reference_match true` and a `--reference_clonotypes` table; `REFERENCE_MATCH` then looks for the run's clonotypes in that reference: an earlier cohort or trial iteration, or published clones of interest (tumour-reactive, antigen-specific). Without both, the step does not run and nothing changes. The Master Summary gains a section for it only when the step ran.

```yaml
run_reference_match: true
reference_clonotypes: "reference/prior_cohort_clones.csv"   # ONE CSV or TSV clone table
reference_match_key: "auto"                                  # or "cdr3b"
```

Setting `--reference_clonotypes` without `--run_reference_match true` only prints a warning and skips the step; `--run_reference_match true` without a table stops the run.

**Reference table.** One CSV or TSV (separator detected, `.gz` allowed): an AIRR rearrangement table or any clone list. Columns are auto-detected, case-insensitively; only CDR3β is required.

| Content | Accepted column names | Required |
|---|---|---|
| CDR3β amino acid | `junction_aa`, `cdr3_aa`, `cdr3aa`, `cdr3b`, `cdr3_beta`, `cdr3`, `aminoAcid`, `TCR_ Clonotype` | yes |
| V / J gene of β | `v_call`, `v_gene`, `vGeneName`, `trbv` / `j_call`, `j_gene`, `jGeneName`, `trbj` | no |
| CDR3α, V / J of α | `cdr3a`, `cdr3_alpha` / `trav`, `v_alpha` / `traj`, `j_alpha` | no |
| Count or frequency | `duplicate_count`, `templates`, `count` / `frequency`, `freq`, `productive_frequency` | no |
| Patient | `patient`, `subject_id`, `subject`, `donor` | no |
| Annotation | `antigen`, `epitope`, `putative_target`, `label`, `species` | no |

Rows whose V or J gene belongs to another chain (TRA, TRD, TRG) are ignored. The reference is named after its file.

**Matching** (`--reference_match_key auto`, the default) is always on the TCR β chain, and uses more of the receptor when the data have it:

1. CDR3β amino acid, exact.
2. plus the **V and J genes** of β, when the reference lists them for every row (compared at gene level, allele dropped; Adaptive names such as `TCRBV05-01` are mapped to IMGT `TRBV5-1`).
3. Reference clones that carry **CDR3α** are matched on CDR3α + CDR3β when the run has paired α/β clones (single-cell runs). The run's paired table has no genes, so this key is CDR3 only. For a bulk run, which is β only, the α chain is not used and these clones are matched on β.

`--reference_match_key cdr3b` matches on CDR3β alone. Whatever the key, the reference's V/J genes (β and α), patient and annotation are reported next to every match, and the `match_key` column says what was used. Similarity-based matching (TCRdist3 / GLIPH2) is not implemented yet (TODO in `bin/reference_match.py`).

| Output | Contents |
|---|---|
| `reference/reference_matches.tsv` | Every (sample, matched clone): count and frequency in this run and in the reference, the run's and the reference's V/J genes, reference patient and annotation, match key |
| `reference/per_sample/<sample>_reference_matches.tsv` | The same, per sample |
| `reference/reference_overlap_summary.tsv` | Per sample and per patient x match key: clones, shared clones, fraction of clones / repertoire shared, fraction of the reference found, Jaccard, Morisita-Horn (needs reference counts or frequencies) |
| `reference/reference_sample_metadata.tsv` | The samplesheet's columns (timepoint, condition, origin...) used to place the matches in the report |

The Master Summary section shows the share of each sample's repertoire in reference clones (coloured by origin or condition), a heat map of which reference clone is in which sample, each clone's frequency over the timepoints of each patient, the overlap per patient and the matched clones with where they were found, and a short guide to interpreting them.

### Clonotype clustering and Master Summary (both modalities)

After the cohort comparison, both modalities run the same chain: a per-cell (single-cell) or per-clonotype (bulk) export → `CLUSTER_TO_SC` (GIANA / GLIPH2 / TCRdist3 clusters mapped onto those rows) → `CONSENSUS_CLUSTERING` → `CLUSTER_ROLLUP` → `MASTER_SUMMARY`. Without a GEX object these steps run on the export table alone. Bulk runs need `run_compare` plus `run_sample` and/or `run_patient`; disable with `--run_clonotype_clustering false`.

All three methods cluster per patient, over all of that patient's samples, and their clusters are mapped onto the rows of that patient only (matched on patient and CDR3β). TCRdist3 clusters are the connected components of the patient's distance matrix at `--tcrdist_radius`, with at least two distinct CDR3β. `TCRDIST3_MATRIX` computes the sparse matrix only out to that radius and cuts the clusters itself, writing `<patient>_tcrdist_cluster_map.tsv` (one row per clone: CDR3β, V gene, count, cluster, cluster size and edge count); `CLUSTER_TO_SC` and `CLUSTER_ROLLUP` read these maps, never the matrices. On the single-cell VDJ+GEX route CoNGA runs before the consensus and is a fourth method: each CoNGA hit clonotype (score < 1) is labelled by its (GEX cluster, TCR cluster) pair. Because the methods label clusters independently, the consensus does not compare labels: two clonotypes are linked when at least `--consensus_min_methods` methods (default 2) place them in the same cluster, and each connected group of linked clonotypes is one consensus cluster. `consensus_cluster_map.tsv` lists, per consensus cluster, its clonotypes, cells, the methods whose agreement built it (`consensus_methods`) and the member clusters of each method.

### Clone plasticity (single-cell, VDJ+GEX route)

`CLONAL_PLASTICITY` measures how much each clone's cell-state mix changes between successive timepoints (Jensen-Shannon divergence, 0 = same mix, 1 = no overlap), with bootstrap confidence intervals and two permutation tests: whether the clone changed at all over time, and whether it changed more than a random set of cells of the same size from the same timepoints (which discounts shifts of the whole population). Clones need at least `--plasticity_min_cells` cells (default 5) at both timepoints. Output: `clonal/plasticity/clonal_plasticity.tsv`, one row per patient, compartment, clone and timepoint pair. Turn it off with `--run_plasticity false`.

With a GEX object (`--input_annotated_object`), `MASTER_SUMMARY` also renders `SC_GEX_Report.html` from `modules/scratch/MASTER_SUMMARY/_sc_gex.qmd` (cell-state map, composition by sample and condition, expansion and clone sharing by cell state, the top clones' cell states over time and on the map, one tab per patient, marker-gene expression of expanded cells, CoNGA, TCRi and consensus clusters by cell state), and the same section is appended to the Master Summary. Other routes get a short stub in its place.

## Results tables (with or without reports)

`RESULTS_EXPORT` writes the run's results to `<outdir>/results/` on every run, including `--run_reports false`. The set is small and non-redundant: every report figure is a view of one of these tables, and `results/README.md` lists their columns and which table each figure comes from.

| Table | One row per |
|---|---|
| `samples.tsv` | sample: metadata and repertoire metrics (clonality, diversity, Hill numbers) |
| `clones.tsv.gz` | sample × TCRβ clonotype: count, frequency, generation probability, VDJdb match, GIANA / GLIPH2 / TCRdist3 / consensus cluster, clonal dynamics call, publicity |
| `clone_tests.tsv.gz` | Fisher test of a clonotype between two timepoints (expansion and contraction) |
| `sample_overlap.tsv` | sample pair: Jaccard, Sørensen, Morisita-Horn |
| `cells.tsv.gz` | cell (single-cell): state, clone, UMAP, CoNGA / TCRi / cluster calls |
| `marker_expression.tsv` | gene × cell state × clone group (GEX route) |
| `tcr_tracking.tsv` | sample: its TCRs from input to analysis. Single-cell: cells and contigs before / after VDJ QC, cells with no GEX barcode partner, alpha-only cells left out of the beta pseudobulk, pseudobulk QC gate, cells and clones analysed, the step that lost most. Bulk: clonotypes and molecules before / after the productive + CDR3 filter |
| `vdj_qc_filter_attrition.tsv` | sample × VDJ QC filter (single-cell): contigs and cells left and removed by each filter, in order |

On the GEX route `SC_MARKER_EXPRESSION` computes the marker-gene table from the Seurat object once; the Master Summary renders from it and never loads the object. The Master Summary's per-figure TSVs are off by default (`--write_figure_tables true` restores them).

## Large cohorts: memory and resume

- `--tcrdist_radius` is also the sparse TCRdist3 cutoff (previously a fixed 50), so the stored matrix holds only the pairs any step uses.
- `--tcrdist_max_patient_clones N` makes `TCRDIST3_MATRIX` fail before computing distances for a patient with more than `N` clones (exit status 3, not retried; the log line starts `TCRDIST_LIMIT` and gives `n_patient_clones`).
- Every run writes a trace (with `peak_rss`), report and timeline to `<outdir>/pipeline_info/`, plus `tcrdist_metrics.tsv` (per patient: input rows, unique CDR3β, clones, sparse `nnz`, radius, wall time, peak RSS). Steps that load a Seurat or H5AD object log an `OBJECT_LOAD` line (file and in-memory size, cells, features).
- `bin/trace_memory_summary.py --trace out/pipeline_info/execution_trace_*.txt --tcrdist-metrics out/pipeline_info/tcrdist_metrics.tsv --scan-logs --outdir out/pipeline_info/memory_summary` ranks memory by process and by patient and extrapolates TCRdist3 memory per clone.
- `-profile aws_spot` (`conf/aws_spot.config`) runs on AWS Batch Spot with retries; keep the work directory on S3 (`-w s3://...`) and pass `-resume`, and completed per-patient tasks are reused after an interruption.

## Key Parameters

All parameters and their defaults are in `nextflow.config`. Supply non-default values in `params.yml`.

**General and stages**

| Parameter | Default | Description |
|---|---|---|
| `--mode` | `bulk` | Modality: `bulk` or `singlecell` |
| `--outdir` | `out` | Output directory |
| `--project_name` | `tcrtoolkit_<date>` | Run name used in the Master Summary |
| `--run_sample` / `--run_compare` / `--run_patient` | `true` / `true` / `false` | Analysis stages (bulk; see Workflow Levels) |
| `--timepoint_order` | — | Comma-separated timepoint order for the reports (default: numeric, else alphabetical) |
| `--cohort_time_col` | `timepoint` | Samplesheet column with time comparable across patients (e.g. binned study days), used by figures spanning several patients (falls back to `timepoint`) |

**Sample stage**

| Parameter | Default | Description |
|---|---|---|
| `--vdjdb_search_scope` / `--vdjdb_v_match` / `--vdjdb_min_confidence` | `0,0,0` / `true` / `1` | VDJdb matching rule: edits allowed (substitutions, indels, total), V-gene agreement, minimum confidence. Loosening it sharply raises false matches |

**Compare stage**

| Parameter | Default | Description |
|---|---|---|
| `--run_selection_test` | `true` | Test clonotype sharing against the generative (OLGA) null |
| `--selection_fdr` | `0.05` | FDR for calling selection candidates |
| `--selection_min_subjects` | `3` | Fewest subjects for the selection test; below this it reports itself as skipped |
| `--selection_anchors` | `assets/olga/anchors_human_trb.tsv.gz` | OLGA sequences that calibrate the selection test's null |
| `--compartment_col` | `origin` | Samplesheet column naming each sample's compartment (e.g. CSF, blood, tumour) |
| `--compartment_match_key` | `junction_aa,v_call` | Clone key for the compartment comparison (or `junction_aa`) |
| `--compartment_top_n` | `15` | Clones per compartment drawn in the flow diagrams |
| `--run_reference_match` | `false` | Turn on the cross-study comparison (off by default; needs `--reference_clonotypes`) |
| `--reference_clonotypes` | — | One reference clone table (CSV/TSV) for the cross-study comparison |
| `--reference_match_key` | `auto` | `auto`: CDR3β plus V/J genes and CDR3α when available; `cdr3b`: CDR3β only |

**Clustering**

| Parameter | Default | Description |
|---|---|---|
| `--use_gliph2` | `true` | GLIPH2 CDR3 motif clustering |
| `--run_clonotype_clustering` | `true` | Cluster-to-row mapping, consensus clustering and rollups |
| `--consensus_min_methods` | `2` | Methods that must agree to link two clonotypes in a consensus cluster |
| `--tcrdist_radius` | `24` | TCRdist3 distance radius for clusters, and the sparse matrix cutoff |
| `--tcrdist_max_patient_clones` | `0` | Fail TCRdist3 early for a patient with more clones than this (0 = no limit) |

**Reports and outputs**

| Parameter | Default | Description |
|---|---|---|
| `--run_reports` | `true` | Render the HTML report notebooks |
| `--run_master_summary` | `true` | Render the Master Summary |
| `--run_results_export` | `true` | Write the core results tables to `results/` (also with `--run_reports false`) |
| `--write_figure_tables` | `false` | Also write each Master Summary figure's data as its own TSV |
| `--quarto_heap_mb` | `16384` | JavaScript heap (MB) for rendering the Master Summary; raise it if rendering runs out of memory on a large cohort |

**Resources and run tracking**

| Parameter | Default | Description |
|---|---|---|
| `--container` | `ghcr.io/karchinlab/tcrtoolkit:main` | Main container image |
| `--max_memory` / `--max_cpus` / `--max_time` | `768.GB` / `192` / `48.h` | Resource caps |
| `--trace_report_suffix` | launch timestamp | Suffix of the trace, report and timeline files in `<outdir>/pipeline_info/` |
| `--aws_queue` / `--aws_region` | — / `us-east-1` | AWS Batch queue and region for `-profile aws_spot` |

**Bulk**

| Parameter | Default | Description |
|---|---|---|
| `--samplesheet` | — | Path or URL to the sample sheet CSV |
| `--input_format` | `airr` | `airr` or `adaptive` |

**Single-cell**

| Parameter | Default | Description |
|---|---|---|
| `--input_vdj_contigs` | — | Cell Ranger VDJ outputs |
| `--sample_sheet` | — | Single-cell sample sheet (`sample`, `path`, …) |
| `--input_annotated_object` | — | Optional annotated GEX Seurat RDS (selects the VDJ+GEX route) |
| `--label_col` | — | Cell-state column of the GEX object (auto-detected from common names when unset) |
| `--subset_tcells` | `true` | Keep only GEX cells whose label matches `--tcell_regex` (set `false` if every cell is a T cell) |
| `--pseudobulk_by_phenotype` | `false` | Pool cells per sample and cell type instead of per sample |
| `--pseudobulk_qc_min_clones` / `--pseudobulk_qc_min_cells` | `25` / `50` | Pseudobulk QC gate |
| `--pseudobulk_qc_mode` | `drop` | `drop` failing units or `hard_stop` the run |
| `--run_conga` / `--run_tcri` | `true` / `true` | CoNGA and TCRi (VDJ+GEX route) |
| `--run_plasticity` / `--plasticity_min_cells` | `true` / `5` | Clone plasticity between timepoints (VDJ+GEX route), and the cells a clone needs at both timepoints |
| `--plasticity_n_boot` / `--plasticity_n_perm` | `1000` / `10000` | Bootstrap resamples and permutations for the plasticity intervals and tests |
| `--sc_container` | `syedsazaidi/scratch-tcr:latest` | Container for the cell-level single-cell steps |
