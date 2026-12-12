# Reproduce the two colon classifications and import published labels for other cancers.
# Run: Rscript 03_assign_subtypes.R /path/to/Analysis
# Requires output/expression from 01_prepare_expression.py.
# Versions: R 4.5.1, CMScaller 0.99.2. Full published templates are retained.
args <- commandArgs(TRUE)
root <- normalizePath(if(length(args)) args[1] else '.', mustWork=TRUE)
suppressPackageStartupMessages({library(CMScaller);library(limma);library(data.table);library(matrixStats)})
stopifnot(as.character(packageVersion('CMScaller')) == '0.99.2')
set.seed(42)
out <- file.path(root, 'output/subtypes');dir.create(out, recursive=TRUE, showWarnings=FALSE)
meta <- read.csv(file.path(root, 'manifests/reference_patients.csv'), stringsAsFactors=FALSE, na.strings=c("", "NA"))
data(templates.CMS);data(anno.orgHs)
checks <- list()
for(ds in c('TCGA','CPTAC')) {
  patients <- meta[meta$dataset == ds & meta$cohort == 'COAD', ]
  block <- if(ds == 'TCGA') 'TCGA' else 'CPTAC_COAD'
  d <- fread(file.path(root, 'output/expression', paste0(block, '_log_expression.tsv.gz')), select=c('gene', patients$id), check.names=FALSE)
  genes <- d[[1]];d[[1]] <- NULL;M <- as.matrix(d);rownames(M) <- genes
  if(ds == 'TCGA') {
    E <- CMScaller::replaceGeneId(M, id.in='symbol', id.out='entrez')
  } else {
    entrez <- anno.orgHs$entrez[match(rownames(M), anno.orgHs$symbol)]
    keep <- !is.na(entrez);E <- M[keep,,drop=FALSE];entrez <- entrez[keep]
    order_rows <- order(entrez, -rowVars(E));E <- E[order_rows,,drop=FALSE];entrez <- entrez[order_rows]
    keep <- !duplicated(entrez);E <- E[keep,,drop=FALSE];rownames(E) <- entrez[keep]
  }
  stopifnot(!anyDuplicated(rownames(E)), all(is.finite(E)))
  E <- limma::normalizeQuantiles(E)
  result <- CMScaller(E, templates=templates.CMS, rowNames='entrez', RNAseq=FALSE,
                     nPerm=1000, seed=42, FDR=0.05, doPlot=FALSE, verbose=FALSE)
  labels <- data.frame(id=colnames(E), subtype=as.character(result$prediction), P=result$p.value, FDR=result$FDR)
  fwrite(labels, file.path(out, paste0(ds, '_CMScaller.csv')))
  index <- match(labels$id, meta$id)
  previous <- meta$subtype[index];current <- labels$subtype
  equal <- (is.na(previous) & is.na(current)) | (!is.na(previous) & !is.na(current) & previous == current)
  checks[[ds]] <- data.frame(dataset=ds, reference_tumors=nrow(labels), labels_matching_snapshot=sum(equal))
  meta$subtype[index] <- current
  cat(ds, 'matching labels:', sum(equal), '/', length(equal), '\n')
  if(!all(equal)) stop('CMScaller labels differ from the frozen primary analysis; inspect the saved classification results')
}
meta$group <- ifelse(is.na(meta$subtype), NA, paste(meta$cohort, meta$subtype, sep=':'))
fwrite(meta, file.path(out, 'reference_patients.csv'))
fwrite(rbindlist(checks), file.path(out, 'classifier_checks.csv'))
writeLines(capture.output(sessionInfo()), file.path(out, 'R_sessionInfo.txt'))
