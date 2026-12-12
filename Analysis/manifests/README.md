# Frozen analysis inputs

- `reference_patients.csv`: all 2,658 scoring-reference tumors, public IDs, expression columns, final labels and label source. Blank subtype means reference-only.
- `CPTAC_expression_files.csv`: exact 747 STAR files for CPTAC log2(TPM + 1).
- `inference_patients.csv` and `bulk_count_files.csv`: all 1,898 RNA-inference patients, exact STAR files, and the evaluation flag for the 1,879 Figure 3 tumors.
- `*_reference_genes.txt`: full source-gene normalization universe for each single-cell reference.
- `*_modeled_genes.txt`: ordered bulk/reference genes retained in the fitted models.
- `common_CCTF_genes.txt`: 62-gene contribution panel.
- `profile_genes.txt`: 70-gene correlation panel.
- `cctf_genes.csv`: the reported 71 genes and five categories.
- `reactome_background_genes.txt` and `reactome_sets.csv`: frozen shared variable genes and effective gene-set membership fingerprints. Obtain the original GMT separately.
- `*_random_sets.gmt` and `random_set_parent_genes.txt`: exact random sets and eligible parent pool used for the supplementary subtype-effect comparison.
- `single_cell_source_files.csv`, `source_urls.json`, and `expected_reference_cell_counts.csv`: original input names, source annotation checksums, source URLs, and expected selection counts.

Internal cancer keys are COAD, HNSC, LUAD, PAAD and STAD in both datasets. They are joining keys, not a claim that CPTAC uses TCGA project names. All IDs are public study identifiers. No expression matrix or clinical outcome is stored in this folder.
