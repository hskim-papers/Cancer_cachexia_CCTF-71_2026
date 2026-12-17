# CCTF-71 analysis and figure/table reproduction

Python and R scripts cover the analyses reported in the manuscript and supplementary materials.
Figure and table reproduction uses one independent Python file per artifact, with the required processed inputs included.
No project-specific Python module, configuration file or style file is needed by a figure script.
Most table scripts read files from `Tables/data/`. Table S23 uses the two patient lists in `Analysis/manifests/`.

## Run

Tested with Python 3.13.1. Install the packages once:

```text
python -m pip install -r requirements.txt
```

Run only the figure or table you need, for example:

```text
python Figure_2/figure2.py
python Figure_3/figure3.py
python Figure_4/figure4.py
python Figure_5/figure5.py
python Figure_S1/figure_s1.py
python Tables/table2.py
python Tables/table_s18.py
python Tables/table_s23.py
```

To reproduce all figures and tables from the included inputs, run `python run_all.py`.

In PyCharm, select the interpreter containing these packages, open the desired Python
file, and click Run. Paths are resolved relative to the script, so the working
directory does not need to be changed.

## Contents

| Artifact | Code | Starting input |
|---|---|---|
| Upstream analyses | `Analysis/` (Python and R; see `Analysis/README.md`) | Public bulk and single-cell expression data, source annotations, and frozen input manifests |
| Figure 1 | `Figure_1/figure1.py` | Patient CCTF GSVA scores |
| Figure 2 | `Figure_2/figure2.py` | Patient CCTF log-expression and gene categories |
| Figure 3 | `Figure_3/figure3.py` | Final RNA fractions and updated-reference CCTF counts |
| Figure 4 | `Figure_4/figure4.py` | TCGA scores for the two selected pathways |
| Figure 5 | `Figure_5/figure5.py` | Subtype profiles for the 70 shared variable genes |
| Supplementary Figure S1 | `Figure_S1/figure_s1.py` | CPTAC scores for the selected pathways |
| Tables 1–2 | `Tables/table1.py`, `Tables/table2.py` | Gene categories; scores and gene profiles |
| Supplementary Tables S1–S26 | `Tables/table_s1.py` … `Tables/table_s26.py` | Inputs listed at the top of each file |

## What is recalculated

The scripts recalculate the displayed tests, effect sizes, gene-enrichment counts,
correlations, all qualifying groups, selected regression analyses, confidence intervals,
gene-exclusion summaries and pathway-screening results from the included processed data.
Table S23 counts CPTAC tumors at each analysis step and checks that the same classified patients and subtype labels were used for the subtype comparisons.
Table 1 and Tables S24 and S26 format curated source annotations. Table S25 sums the cell counts for each reference population.
Tables S2/S3 retain the HC3 covariance estimator used for the saved omnibus P values;
Table S17 retains the same estimator for the adjusted subtype contrasts.

The figure and table scripts reproduce the reported outputs from the included processed data. Upstream analysis code is provided separately in the Analysis folder, including expression preprocessing, subtype assignment, GSVA and ESTIMATE scoring, single-cell reference construction, and BayesPrism inference. Required source data and execution instructions are described in Analysis/README.md.

## Outputs

Figures are written beside their script in `Figure_*_output/` as SVG, PDF and 600-dpi PNG,
with the plotted numerical results as CSV. The complete Figure 4 is SVG, preserving
its original editable panel A; panels B/C also have PDF and PNG versions.

Each table is written to `Tables/output/<table>/` as HTML, TSV and CSV, with unrounded
values in a separate CSV. Table S18 also creates an Excel workbook with the existing
sheet name, headers, layout and formatting. HTML and TSV files can be copied into Word.
Word pagination, tracked changes and reference-manager fields are not reproduced.

Arial is used when available; a fallback font is used otherwise. Minor font and
spacing differences are possible across operating systems.

## Data

The analysis snapshot is 12 December 2026. It contains 1,183 classified TCGA and
700 classified CPTAC tumors. Figure 3 uses 1,179 TCGA and 700 CPTAC tumors.
In CPTAC, 747 tumors were used for GSVA scoring and 719 for BayesPrism inference.
The same 700 classified tumors were included in the subtype comparisons in Figures 1–3 (Table S23).

TCGA expression is from Xena Toil and CPTAC expression is log2(GDC STAR TPM + 1).
CCTF GSVA scoring was joint across five cancers within TCGA and separate by cancer
within CPTAC. Cohorts are analyzed separately. Figure 3 uses six reference populations
and updated-reference contributions across 62 common modeled CCTF genes.

Required input files and their descriptions are listed at the top of each script. Internal cancer codes are
joining keys, including in CPTAC. Patient identifiers are public study identifiers.
Gene categories and single-cell reference sources are included as annotation inputs.

The scripts and inputs can be copied to a new directory and run without the original
research workspace. The figure and table scripts require no network access. Upstream analyses require the source data specified in Analysis/README.md.
