# Analysis code for the CCTF-71 manuscript

This folder contains the upstream analysis code for the final manuscript and its supplementary tables. Place it next to `Figure_1` through `Figure_5`, `Figure_S1`, and `Tables` in the repository. Keep `manifests` and `helpers` with the scripts.

The figure/table scripts already run from the processed data supplied in those folders. Running this folder is only necessary to rebuild expression matrices, scores, cell references, and BayesPrism results. Large sequencing matrices are not included.

## Scripts

| File | Calculation | Main output |
| --- | --- | --- |
| `01_prepare_expression.py` | TCGA Toil expression, CPTAC GDC TPM, and GDC raw counts | Gene-by-patient matrices |
| `03_assign_subtypes.R` | CMScaller in both colon cohorts; published labels for other cancers | Patient subtype labels |
| `02_calculate_scores.R` | GSVA, official ESTIMATE, random-set scores, and Reactome CCTF-exclusion analysis | Patient scores and subtype gene profiles |
| `04_build_single_cell_references.py` | Select and pool author-annotated tumor-derived cells | Six-type reference probabilities |
| `05_run_bayesprism.R` | Initial inference, reference update, and updated-reference inference | Final RNA fractions and gene-specific CCTF counts |
| `06_export_figure_table_inputs.py` | Convert the results to the existing plotting/table input formats | Figure and table CSV files |

Run in the order **01 → 03 → 02 → 04 → 05 → 06**. Step 03 precedes scoring so that rebuilt colon labels are used in downstream summaries. The unchanged published labels are provided in `manifests/reference_patients.csv`; they are not newly predicted.

## Software

The original analysis used R 4.5.1, GSVA 2.2.1, CMScaller 0.99.2, estimate 1.0.13, and BayesPrism 2.2.3. Python code uses Python 3.13.1 and the packages in `requirements.txt`.

```bash
python -m pip install -r requirements.txt
```

Install R packages in an R session. Use an isolated R library if an existing project uses different versions.

```r
install.packages(c("BiocManager", "remotes", "data.table", "Rcpp", "digest"))
BiocManager::install(version = "3.21")
BiocManager::install(c("GSVA", "BiocParallel", "matrixStats", "limma"))
remotes::install_github("peterawe/CMScaller",
  ref = "401b5fa77748c651b1109c315faa24852ea7e720", upgrade = "never")
remotes::install_github("Danko-Lab/BayesPrism", subdir = "BayesPrism",
  ref = "19052052a6f30833b27e2148294459b0ba2f923e", upgrade = "never")
install.packages("https://r-forge.r-project.org/src/contrib/estimate_1.0.13.tar.gz",
  repos = NULL, type = "source")
```

The scripts check the main analysis package versions. The ESTIMATE source is also archived in the public `r-forge/estimate` repository at commit `abd60e4979c50a88407f7bfb9211687cb443abc6`, under `pkg/estimate`. A C++ compiler is required for the supplied sampler helper. Rtools is needed on Windows; Linux or WSL is recommended for the full BayesPrism run. Windows runs patient fits serially. Runtime and memory depend strongly on the number of workers; start with one or two workers.

## 1. Expression and raw-count inputs

Download UCSC Xena Toil [TcgaTargetGtex_RSEM_Hugo_norm_count.gz](https://toil.xenahubs.net/download/TcgaTargetGtex_RSEM_Hugo_norm_count.gz) to `inputs/`. These values are already log2(normalized count + 1). The script selects the exact primary-tumor columns in the manifest. An exact subset of those columns from the same matrix is also accepted.

```bash
python 01_prepare_expression.py --expression --toil inputs/TcgaTargetGtex_RSEM_Hugo_norm_count.gz --download
python 01_prepare_expression.py --bulk --download
```

GDC download URLs, file UUIDs and MD5 checksums are frozen in `manifests/CPTAC_expression_files.csv` and `manifests/bulk_count_files.csv`. A current GDC search is deliberately not substituted for the selected files. Both are open primary-tumor STAR files. Cached downloads can be placed at `inputs/gdc/<file_uuid>.tsv`; omit `--download` to require local files.

For expression analysis, CPTAC `tpm_unstranded` values sharing a symbol are summed in linear TPM and transformed as log2(TPM + 1). TCGA expression is not retransformed, and unexpected duplicate TCGA symbols cause an error. For BayesPrism, integer `unstranded` counts are summed by symbol. TPM is never supplied to BayesPrism.

The scoring population comprises 1,911 TCGA and 747 CPTAC tumors, including unclassified tumors. The classified populations comprise 1,183 and 700 tumors. The inference manifest contains 1,898 tumors; 1,879 have the labels and count data used in Figure 3 (1,179 TCGA and 700 CPTAC). Reference updating includes all inference patients, not only the classified subset.

The modeled and full-reference gene lists are frozen per cancer. They preserve the gene universe used in the final analysis, including the original bulk/reference intersection and prior high-expression filtering. The historical bulk filter excluded genes exceeding 1% of expression in more than 10% of patients in either the count or TPM representation. This release uses the resulting lists directly and does not repeat the earlier count-versus-TPM comparison. The lists are independent of the later fibroblast cell-selection revision. The CCTF contribution denominator uses the same 62 modeled genes in every cancer.

## 2. Subtypes

```bash
Rscript 03_assign_subtypes.R .
```

Both colon cohorts use full CMScaller templates, quantile-normalized log expression, `RNAseq=FALSE`, 1,000 permutations, seed 42 and FDR < 0.05. The script exports classification results and checks against the frozen labels. It does not exclude CCTF genes from classifier inputs.

Other labels are imported from the published annotations listed in the manuscript: TCGA molecular-subtype annotations; Huang et al. author transcriptional labels for CPTAC head and neck cancer; Satpathy et al. 2025 Table S1A `TCGA.subtype` labels for CPTAC lung adenocarcinoma; Bailey pancreatic labels obtained through pdacR; and published gastric genomic subtype annotations. The lung annotation source is [Zenodo record 15554756](https://zenodo.org/records/15554756). Public patient IDs and the extracted labels are included in the manifest. The earlier head/neck and lung nearest-centroid predictions are not used.

## 3. GSVA, ESTIMATE and pathway scores

Obtain `c2.cp.reactome.v2026.1.Hs.symbols.gmt` from [MSigDB](https://www.gsea-msigdb.org/gsea/msigdb/human/collections.jsp) and put it in `inputs/`. Use this release, not a newer GMT.

```bash
Rscript 02_calculate_scores.R . inputs/c2.cp.reactome.v2026.1.Hs.symbols.gmt 4 all
```

TCGA GSVA uses the five cancer types together; CPTAC GSVA uses each cancer separately. Both use Gaussian kernels, tau = 1, maxDiff = TRUE and absRanking = FALSE. The full expression matrix is the scoring background. CCTF-71 has 71 effective genes in TCGA and 70 in CPTAC; TNFRSF6B is constant at zero in CPTAC and is removed by GSVA.

Within-cancer z-scores use the mean and sample standard deviation of all reference tumors. Subtype gene profiles are the medians of those patient-level gene z-scores across the fixed 70 shared variable CCTF genes. These profiles supply the Figure 5 correlations and group-selection tables.

The original Reactome screening uses 1,454 frozen effective sets. The script checks their membership against the recorded fingerprints. Removing CCTF genes leaves 1,450 eligible sets; the full expression background remains unchanged. Random-set memberships are supplied in two GMT files, preserving the original 1,000 sets of 71 or 70 genes. These sets were sampled from the eligible cytokine–cytokine receptor gene pool, with CCTF genes eligible for sampling. They are used for the supplementary subtype-effect comparison, not as a new test of G1/G2 gene-profile correlations.

ESTIMATE uses the official `estimate` package, its common-gene background and `platform="illumina"`, on the same expression inputs. The platform choice follows the original analysis. No custom implementation replaces the package.

For a shorter check, run `Rscript 02_calculate_scores.R . unused 1 cctf` or use `estimate` as the last argument. Full figure/table export requires `all` mode.

## 4. Single-cell data

Put the following files directly in `inputs/single_cell/`. File names and source annotation checksums are listed in `manifests/single_cell_source_files.csv`.

| Cancer | Source | Required files |
| --- | --- | --- |
| Colon | [GSE144735](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE144735) | `GSE144735_processed_KUL3_CRC_10X_annotation.txt.gz`; `GSE144735_processed_KUL3_CRC_10X_raw_UMI_count_matrix.txt.gz` |
| Head and neck | [GSE181919](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE181919) | `GSE181919_Barcode_metadata.txt.gz`; `GSE181919_UMI_counts.txt.gz` |
| Lung | [GSE131907](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE131907) | `GSE131907_Lung_Cancer_cell_annotation.txt.gz`; `GSE131907_Lung_Cancer_raw_UMI_matrix.txt.gz` |
| Pancreas | [CRA001160](https://ngdc.cncb.ac.cn/gsa/browse/CRA001160) | Raw `PDAC.tar.gz`, renamed `CRA001160_PDAC_verified_download.tar.gz`; `all_celltype.txt`, renamed `PAAD_author_all_celltype.txt` |
| Gastric | [GSE183904](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE183904) and [3CA Kumar2022 annotations](https://www.weizmann.ac.il/sites/3CA/othermodels) | Extract `GSM*_sample*.csv.gz` from `GSE183904_RAW.tar`; extract `Cells.csv` from the 3CA Kumar2022 metadata archive |

Direct pancreatic downloads: [raw matrices](https://download.cncb.ac.cn/gsa/CRA001160/other_files/PDAC.tar.gz) and [author annotations](https://download.cncb.ac.cn/gsa/CRA001160/other_files/all_celltype.txt). The source gastric metadata archive URL is recorded in `manifests/source_urls.json`.

```bash
python 04_build_single_cell_references.py --select-only
python 04_build_single_cell_references.py
python 04_build_single_cell_references.py --cancers PAAD --stellate
```

The first command checks selection only. Expected six-type cell totals are 7,830, 23,073, 49,195, 33,085 and 111,787 for colon, head/neck, lung, pancreas and gastric cancer. No cell-type cap or equal-donor weighting is applied. Missing annotations and pericyte/smooth-muscle populations are excluded. Literal Undetermined/Unknown annotations are retained when they map to an accepted parent population. The code contains the exact source-field mappings, including refined lung annotations and gastric STF1/STF3 fibroblasts. Gastric barcode matches are checked against the author-reported detected-gene counts.

UMIs are pooled within each cell type across donors. Each full-gene profile is smoothed with epsilon = 1e-8, restricted to the fixed modeled genes, and renormalized. The pancreatic sensitivity adds 5,284 author-annotated stellate cells as a seventh type.

## 5. BayesPrism

```bash
Rscript 05_run_bayesprism.R . COAD 4
Rscript 05_run_bayesprism.R . HNSC 4
Rscript 05_run_bayesprism.R . LUAD 4
Rscript 05_run_bayesprism.R . PAAD 4
Rscript 05_run_bayesprism.R . STAD 4
Rscript 05_run_bayesprism.R . PAAD 4 stellate
```

The script updates epithelial references per patient and nonmalignant references jointly within each cancer and cohort. It then re-estimates gene-specific posterior counts with the updated references. Counts are summed over the fixed 62-gene panel, converted to percentages per patient, and later averaged by subtype. The seven-type sensitivity includes stellate cells in the denominator.

The C++ helper is the validated translation of the BayesPrism gene-specific Gibbs sampler used in the analysis. Each run checks its output against the official R sampler before fitting. The helper uses R's random-number generator. Its upstream attribution and GPL license are in `helpers/`. The official BayesPrism reference update is used without replacement.

Fits are cached under `output/bayesprism/`. Input hashes prevent reuse after changing the reference, counts or inference roster. Full runs require substantial compute time and disk space; they are not needed to reproduce plots from the already published processed inputs.

## 6. Connect to the figure and table scripts

```bash
python 06_export_figure_table_inputs.py
```

This writes `output/reproduction_inputs/Figure_1/`, etc., and `output/reproduction_inputs/Tables/data/`. It does not overwrite the published inputs by default. After checking them, copy these generated files into the corresponding repository folders, or explicitly use `--destination ..` when running from `Analysis`.

The existing Python table scripts perform the downstream tests, BH corrections, ANCOVA/covariate analyses, effect sizes, group selection, threshold sensitivity, top-gene exclusion, RNA-fraction benchmarking and pathway contrasts. Clinical covariates, independent purity values, reference-source descriptions and recorded bootstrap states are supplied in the existing `Tables/data` folder and are reused by the exporter. Their public processed data are sufficient for those analyses; this folder does not redownload clinical records or infer purity measurements.

The package deliberately excludes response-only GDC harmonization, BMI/cachexia-cohort checks and superseded classifiers. No manuscript or response document is edited by these scripts.

## Upload

Upload the whole `Analysis` folder, including `manifests`, `helpers`, `README.md` and `requirements.txt`. Do not upload local `inputs` or `output` directories. Keep the already published figure/table folders unchanged unless you intentionally replace their processed inputs.

## Validation performed for this release

The portable scripts reproduced all 393 colon label assignments, CCTF GSVA scores for all 2,658 reference tumors, the 70-gene subtype profiles, and official ESTIMATE scores. Numerical differences in GSVA and profiles were below 7e-15; ESTIMATE scores were identical. Cell selections matched all five final references, and the colon reference was rebuilt from raw UMI counts. A four-patient BayesPrism test completed initial inference, reference updating and final inference, with exact agreement between the C++ and official R samplers. All Reactome membership fingerprints and the figure/table export formats were checked.

The full 1,898-patient BayesPrism run, full pooling of the other four references, and all Reactome/random-set GSVA scores were not rerun during packaging. Their implementation follows the archived analysis code. See `validation.json` for the checked scope and tolerances.
