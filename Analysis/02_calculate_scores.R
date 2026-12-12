# Calculate CCTF, Reactome, random-set and official ESTIMATE scores.
# Run: Rscript 02_calculate_scores.R /path/to/Analysis /path/to/c2.cp.reactome.v2026.1.Hs.symbols.gmt 4 all
# Last argument: all, cctf, or estimate. The GMT is only needed for all.
# TCGA is scored jointly across five cancers; CPTAC is scored separately by cancer.
# Expression backgrounds include all reference tumors, including unclassified tumors.
args <- commandArgs(TRUE)
root <- normalizePath(if(length(args)) args[1] else '.', mustWork=TRUE)
gmtfile <- if(length(args)>=2) args[2] else ''
cores <- if(length(args)>=3) as.integer(args[3]) else 1L
mode <- if(length(args)>=4) args[4] else 'all'
stopifnot(mode %in% c('all','cctf','estimate'), cores>=1)
suppressPackageStartupMessages({library(data.table);library(GSVA);library(BiocParallel);library(matrixStats)})
stopifnot(as.character(packageVersion('GSVA')) == '2.2.1')
set.seed(42)
out <- file.path(root, 'output/scores');dir.create(out, recursive=TRUE, showWarnings=FALSE)
meta_path <- file.path(root, 'output/subtypes/reference_patients.csv')
if(!file.exists(meta_path)) meta_path <- file.path(root, 'manifests/reference_patients.csv')
meta <- read.csv(meta_path, stringsAsFactors=FALSE, na.strings=c("", "NA"))
core <- fread(file.path(root, 'manifests/cctf_genes.csv'))$gene
stopifnot(length(core)==71, !anyDuplicated(core))
profile_genes <- readLines(file.path(root, 'manifests/profile_genes.txt'))
read_gmt <- function(path) {
  x <- strsplit(readLines(path), '\t')
  setNames(lapply(x, function(v) unique(v[-c(1,2)])), vapply(x, '[', character(1), 1))
}
if(mode=='all') {
  stopifnot(file.exists(gmtfile))
  background <- readLines(file.path(root, 'manifests/reactome_background_genes.txt'))
  source_sets <- read_gmt(gmtfile)
  expected <- fread(file.path(root, 'manifests/reactome_sets.csv'))
  stopifnot(all(expected$pathway %in% names(source_sets)))
  reactome <- lapply(source_sets[expected$pathway], function(g) sort(intersect(g, background), method="radix"))
  stopifnot(all(lengths(reactome)==expected$n_genes))
  if(!requireNamespace('digest', quietly=TRUE)) stop('Install the digest R package')
  hashes <- vapply(reactome, function(g) digest::digest(paste(g, collapse='\n'), algo='sha256', serialize=FALSE), character(1))
  stopifnot(identical(unname(hashes), expected$sha256_sorted_genes))
  excluded <- lapply(reactome, function(g) setdiff(g, core))
  excluded <- excluded[lengths(excluded)>=10 & lengths(excluded)<=5000]
  stopifnot(length(reactome)==1454, length(excluded)==1450)
  overlap <- data.frame(pathway=names(reactome), n_original=lengths(reactome),
                        n_overlap=vapply(reactome,function(g)sum(g %in% core),integer(1)),
                        overlap_genes=vapply(reactome,function(g)paste(sort(intersect(g,core),method="radix"),collapse=';'),character(1)))
  overlap$n_excluded <- overlap$n_original-overlap$n_overlap
  overlap$eligible <- overlap$pathway %in% names(excluded)
  overlap$membership_changed <- overlap$n_overlap>0
  fwrite(overlap, file.path(out,'reactome_gene_overlap.csv'))
}
if(mode %in% c('all','estimate')) {
  stopifnot(requireNamespace('estimate', quietly=TRUE), as.character(packageVersion('estimate'))=='1.0.13')
  suppressPackageStartupMessages(library(estimate))
  data('SI_geneset', package='estimate', envir=.GlobalEnv)
  common <- new.env();data('common_genes', package='estimate', envir=common)
}
backend <- if(.Platform$OS.type=='windows' || cores==1) SerialParam() else MulticoreParam(cores, progressbar=FALSE)
score_tables <- expression_tables <- profile_tables <- estimate_tables <- list()
for(block in c('TCGA','CPTAC_COAD','CPTAC_HNSC','CPTAC_LUAD','CPTAC_PAAD','CPTAC_STAD')) {
  rr <- if(block=='TCGA') meta[meta$dataset=='TCGA',] else meta[meta$dataset=='CPTAC' & meta$cohort==sub('CPTAC_','',block),]
  d <- fread(file.path(root,'output/expression',paste0(block,'_log_expression.tsv.gz')), check.names=FALSE)
  genes <- d[[1]];d[[1]] <- NULL;M <- as.matrix(d);rownames(M) <- genes;M <- M[,rr$id,drop=FALSE]
  stopifnot(!anyDuplicated(genes), all(is.finite(M)))
  effective_core <- intersect(core,rownames(M)[rowSds(M)>0])
  stopifnot(length(effective_core)==if(block=='TCGA')71L else 70L)
  fwrite(data.frame(gene=core,effective=core %in% effective_core),file.path(out,paste0(block,'_CCTF_coverage.csv')))
  cat('Scoring',block,ncol(M),'tumors\n');flush.console()
  if(mode %in% c('all','cctf')) {
    sets <- list(CCTF71=core)
    if(mode=='all') {
      null <- read_gmt(file.path(root,'manifests',paste0(if(block=='TCGA')'TCGA' else 'CPTAC','_random_sets.gmt')))
      sets <- c(sets, reactome, setNames(excluded,paste0('EXCLUDED__',names(excluded))), null)
      stopifnot(all(background %in% rownames(M)),all(rowSds(M[background,,drop=FALSE])>0))
    }
    scores <- gsva(gsvaParam(M, sets, kcdf='Gaussian', tau=1, maxDiff=TRUE, absRanking=FALSE,
                            minSize=10, maxSize=5000), verbose=FALSE, BPPARAM=backend)
    stopifnot(nrow(scores)==length(sets),all(is.finite(scores)))
    fwrite(data.frame(id=rr$id,t(scores),check.names=FALSE),file.path(out,paste0(block,'_GSVA.csv.gz')))
    rr$gsva <- as.numeric(scores['CCTF71',]);rr$GSVA_z <- NA_real_
    for(co in unique(rr$cohort)) {
      ii <- which(rr$cohort==co)
      rr$GSVA_z[ii] <- (rr$gsva[ii]-mean(rr$gsva[ii]))/sd(rr$gsva[ii])
      E <- M[profile_genes,ii,drop=FALSE]
      stopifnot(all(rowSds(E)>0))
      Z <- sweep(sweep(E,1,rowMeans(E),'-'),1,rowSds(E),'/')
      for(st in unique(na.omit(rr$subtype[ii]))) {
        jj <- which(rr$subtype[ii]==st & !is.na(rr$subtype[ii]))
        v <- apply(Z[,jj,drop=FALSE],1,median)
        profile_tables[[paste(block,co,st)]] <- data.frame(dataset=rr$dataset[ii[1]],cohort=co,subtype=st,group=paste(co,st,sep=':'),t(v),check.names=FALSE)
      }
    }
    score_tables[[block]] <- rr
    expression_tables[[block]] <- data.frame(rr[,c('id','dataset','cohort','patient','subtype','group')],t(M[core,,drop=FALSE]),check.names=FALSE)
  }
  if(mode %in% c('all','estimate')) {
    keep <- intersect(common$common_genes$GeneSymbol,rownames(M))
    E <- M[keep,,drop=FALSE];colnames(E) <- paste0('S',seq_len(ncol(E)))
    input <- file.path(out,paste0(block,'_ESTIMATE_input.gct'))
    estimate::outputGCT(as.data.frame(E),input)
    destination <- file.path(out,paste0(block,'_ESTIMATE.gct'))
    estimate::estimateScore(input,destination,platform='illumina')
    result <- fread(destination,skip=2,check.names=FALSE)
    labels <- result[[1]];result[[1]]<-NULL;result[[1]]<-NULL
    A <- as.matrix(result);rownames(A)<-labels
    estimate_tables[[block]] <- data.frame(id=rr$id,StromalScore=as.numeric(A['StromalScore',]),ImmuneScore=as.numeric(A['ImmuneScore',]),ESTIMATEScore=as.numeric(A['ESTIMATEScore',]))
  }
  rm(M,d);gc()
}
if(length(score_tables)) {
  all_scores <- rbindlist(score_tables,fill=TRUE)
  fwrite(all_scores,file.path(out,'patient_CCTF_GSVA_reference.csv'))
  fwrite(all_scores[!is.na(subtype)],file.path(out,'patient_CCTF_GSVA_classified.csv'))
  fwrite(rbindlist(expression_tables),file.path(out,'CCTF_expression.csv.gz'))
  fwrite(rbindlist(profile_tables),file.path(out,'CCTF_gene_profiles.csv'))
}
if(length(estimate_tables)) fwrite(rbindlist(estimate_tables),file.path(out,'patient_ESTIMATE_scores.csv'))
writeLines(capture.output(sessionInfo()),file.path(out,'R_sessionInfo.txt'))
