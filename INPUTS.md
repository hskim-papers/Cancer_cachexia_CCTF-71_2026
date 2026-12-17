# Required inputs

All files below are included. CSV files ending in `.gz` are gzip-compressed and are read directly by pandas.
For a single figure, copy its Python file and the listed inputs together. For most tables, place the listed inputs in a `data/` subfolder beside the script. For Table S23, keep `Tables/table_s23.py` and the two patient lists in `Analysis/manifests/` under the same repository root.

## Figure inputs

| Script | Required files |
|---|---|
| `figure1.py` | `figure1_data.csv` |
| `figure2.py` | `figure2_expression.csv.gz`, `gene_categories.csv` |
| `figure3.py` | `figure3_data.csv.gz` |
| `figure4.py` | `figure4_data.csv.gz` |
| `figure5.py` | `figure5_profiles.csv` |
| `figure_s1.py` | `figure_s1_data.csv.gz` |

## Table inputs

| Table | Script | Files in `Tables/data/` unless otherwise indicated |
|---|---|---|
| Table1 | `table1.py` | `gene_categories.csv` |
| Table2 | `table2.py` | `cctf_scores_classified.csv`, `cctf_gene_profiles.csv` |
| S1 | `table_s1.py` | `patient_estimate_scores.csv` |
| S2 | `table_s2.py` | `patient_covariates.csv` |
| S3 | `table_s3.py` | `patient_covariates.csv` |
| S4 | `table_s4.py` | `cctf_scores_classified.csv`, `TCGA_random_set_scores.csv.gz`, `CPTAC_random_set_scores.csv.gz` |
| S5 | `table_s5.py` | `cctf_scores_classified.csv`, `key_gsva_contrasts.csv` |
| S6 | `table_s6.py` | `patient_rna_contributions.csv.gz` |
| S7 | `table_s7.py` | `rna_benchmarks.csv` |
| S8 | `table_s8.py` | `rna_benchmarks.csv` |
| S9 | `table_s9.py` | `rna_benchmarks.csv` |
| S10 | `table_s10.py` | `TCGA_updated_gene_counts.csv.gz` |
| S11 | `table_s11.py` | `TCGA_updated_gene_counts.csv.gz` |
| S12 | `table_s12.py` | `TCGA_updated_gene_counts.csv.gz` |
| S13 | `table_s13.py` | `patient_rna_contributions.csv.gz` |
| S14 | `table_s14.py` | `patient_rna_contributions.csv.gz`, `pancreas_seven_cell_patients.csv` |
| S15 | `table_s15.py` | `cctf_scores_classified.csv`, `cctf_gene_profiles.csv` |
| S16 | `table_s16.py` | `cctf_scores_classified.csv`, `cctf_gene_profiles.csv` |
| S17 | `table_s17.py` | `patient_estimate_scores.csv` |
| S18 | `table_s18.py` | `reactome_scores_original.csv.gz`, `s18_workbook_style.json` |
| S19 | `table_s19.py` | `reactome_scores_original.csv.gz`, `reactome_scores_excluded.csv.gz`, `reactome_gene_overlap.csv` |
| S20 | `table_s20.py` | `reactome_scores_original.csv.gz`, `reactome_scores_excluded.csv.gz` |
| S21 | `table_s21.py` | `selected_pathway_scores.csv.gz`, `pathway_bootstrap_states.json` |
| S22 | `table_s22.py` | `selected_pathway_scores.csv.gz`, `pathway_bootstrap_states.json` |
| S23 | `table_s23.py` | `Analysis/manifests/reference_patients.csv`, `Analysis/manifests/inference_patients.csv` |
| S24 | `table_s24.py` | `reference_sources.csv` |
| S25 | `table_s25.py` | `reference_annotations.csv`, `reference_sources.csv` |
| S26 | `table_s26.py` | `reference_annotations.csv` |

## Column definitions

- `dataset`: TCGA or CPTAC. `cohort`: COAD, HNSC, LUAD, PAAD or STAD (internal joining keys).
- `patient`: public study identifier. `id`: composite identifier. `subtype`: final label; blank means reference-only. `group`: cancer and subtype joined by a colon.
- `gsva`: original CCTF GSVA score. Figure 1 recomputes within-cancer z-scores from all reference tumors.
- Gene-expression columns: log2-normalized TCGA Toil expression or log2(CPTAC TPM + 1).
- Gene-profile columns: subtype medians of patient-level within-cancer/cohort gene z-scores, standardized with the reference mean and sample standard deviation.
- `theta_final`: final RNA fraction, summing to one per patient. `updated_count`: updated-reference CCTF count across the common 62-gene panel. `updated_pct`: its percentage of total modeled CCTF RNA.
- RNA cell-type keys: `malignant` = tumor epithelial, `CAF` = fibroblasts, `myeloid` = myeloid, `TNK` = T/NK, `Bcell` = B cell, `endo` = endothelial. These legacy keys do not imply additional malignancy/CAF validation.
- `ImmuneScore`, `StromalScore`: previously obtained with the estimate R package. `purity`: independent DNA- or pathology-based estimate available for that tumor.
- `age_years`, `sex`, `stage`, `HPV`: analysis-ready covariates. Models omit cases missing the covariates required for that model.
- Columns beginning `REACTOME_` or `Full__REACTOME_`: previously calculated patient pathway GSVA scores. `NULL_` columns: scores for the size-matched random gene sets.
- `TCGA_updated_gene_counts.csv.gz`: one patient-gene row, with one posterior-count column per cell type.
- `reference_patients.csv` lists GSVA patients. A nonempty subtype identifies patients included in subtype comparisons. `inference_patients.csv` lists BayesPrism patients, with `evaluation_patient` marking those used in subtype comparisons. Table S23 uses CPTAC only.
- `reference_annotations.csv`: author annotation, assigned reference cell type and number of eligible cells.
- `pathway_bootstrap_states.json`: starting random-generator states recorded from the original seed-42 stream. This allows the two pathway tables to be reproduced independently with identical bootstrap intervals.
- `s18_workbook_style.json`: workbook presentation only. All candidate-pathway result rows are recalculated from scores.

## Original public sources

- TCGA expression: UCSC Xena Toil RSEM normalized-count expression. CPTAC expression: GDC STAR `tpm_unstranded`.
- Single-cell reference accessions: GSE144735 (KUL3), GSE181919, GSE131907, CRA001160 and GSE183904. Eligibility and author-label mapping are in Tables S24 and S26.
- Full sequencing matrices, GSVA/ESTIMATE implementations and BayesPrism fitting are upstream of this release. The provided processed inputs are sufficient to recreate the displayed figures and tables.
