# Fit BayesPrism with the primary references and export updated-reference CCTF counts.
# Run: Rscript 05_run_bayesprism.R /path/to/Analysis COAD 4
# Pancreatic sensitivity: Rscript 05_run_bayesprism.R /path/to/Analysis PAAD 4 stellate
# Requires outputs from 01_prepare_expression.py --bulk and 04_build_single_cell_references.py.
# R 4.5.1; BayesPrism 2.2.3; seed 42 for each patient and reference update.
# Gibbs controls: 1000 iterations, 500 burn-in, thinning 2, Dirichlet alpha 1.
# Initial counts are intermediate fits. Only updated-reference counts are exported for Figure 3B.
args <- commandArgs(TRUE)
stopifnot(length(args)>=2)
root <- normalizePath(args[1],mustWork=TRUE);co <- args[2]
cores <- if(length(args)>=3) as.integer(args[3]) else 1L
stellate <- length(args)>=4 && args[4]=='stellate'
stopifnot(co %in% c('COAD','HNSC','LUAD','PAAD','STAD'),cores>=1,!stellate || co=='PAAD')
if(.Platform$OS.type=='windows') cores <- 1L
# The snow worker launcher cannot use a package path containing spaces.
snow_path <- find.package('snow')
if(grepl(' ',snow_path,fixed=TRUE)) {
  runtime <- file.path(tempdir(),'bayesprism_snow')
  if(grepl(' ',runtime,fixed=TRUE)) stop('Install snow in an R library whose path has no spaces')
  dir.create(runtime,showWarnings=FALSE)
  stopifnot(file.copy(snow_path,runtime,recursive=TRUE))
  .libPaths(c(runtime,.libPaths()))
}
Sys.setenv(R_LIBS_USER=paste(.libPaths(),collapse=.Platform$path.sep))
suppressPackageStartupMessages({library(BayesPrism);library(data.table);library(Rcpp)})
stopifnot(as.character(packageVersion('BayesPrism'))=='2.2.3')
Sys.setenv(OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1)
tag <- paste0(co,if(stellate)'_stellate' else '')
work <- file.path(root,'output/bayesprism',tag)
for(d in c('initial','updated_references','final','cpp_cache'))dir.create(file.path(work,d),recursive=TRUE,showWarnings=FALSE)
sourceCpp(file.path(root,'helpers/initial_gibbs.cpp'),cacheDir=file.path(work,'cpp_cache'))
phi_file <- file.path(root,'output/references',paste0(tag,'_phi.tsv.gz'))
count_file <- file.path(root,'output/expression',paste0(co,'_counts.tsv.gz'))
job_file <- file.path(root,'manifests/inference_patients.csv')
signature <- unname(tools::md5sum(c(phi_file,count_file,job_file)))
lock <- file.path(work,'input_hashes.rds')
if(file.exists(lock))stopifnot(identical(readRDS(lock),signature)) else saveRDS(signature,lock)
ph <- fread(phi_file,check.names=FALSE);genes<-ph[[1]];ph[[1]]<-NULL
phi <- t(as.matrix(ph));colnames(phi)<-genes;axes<-rownames(phi)
stopifnot(identical(axes,c('malignant','CAF','myeloid','TNK','Bcell','endo',if(stellate)'stellate')),
          all(phi>0),max(abs(rowSums(phi)-1))<1e-8)
d <- fread(count_file,check.names=FALSE);stopifnot(identical(d[[1]],genes));d[[1]]<-NULL;Xall<-as.matrix(d);rownames(Xall)<-genes;rm(d)
jobs <- read.csv(job_file,stringsAsFactors=FALSE, na.strings=c("", "NA"));jobs<-jobs[jobs$cohort==co,]
jobs$evaluation_patient <- tolower(as.character(jobs$evaluation_patient))=='true'
stopifnot(setequal(colnames(Xall),jobs$id),!anyDuplicated(jobs$id),all(Xall>=0),all(Xall==floor(Xall)),all(Xall<=.Machine$integer.max))
panel <- readLines(file.path(root,'manifests/common_CCTF_genes.txt'));stopifnot(length(panel)==62,all(panel %in% genes))
validation <- list()
validate_sampler <- function(x,p,label) {
  idx<-BayesPrism:::get.gibbs.idx(list(chain.length=200,burn.in=100,thinning=2))
  set.seed(314);a<-BayesPrism:::sample.Z.theta_n(X_n=x,phi=p,alpha=1,gibbs.idx=idx)
  set.seed(314);b<-initial_gibbs_cpp(x,p,chain_length=200,burn_in=100)
  check<-data.frame(stage=label,Z_gap=max(abs(a$Z_n-b$Z_n)),theta_gap=max(abs(a$theta_n-b$theta_n)))
  stopifnot(check$Z_gap==0,check$theta_gap==0)
  check
}
validation[['initial']]<-validate_sampler(Xall[,jobs$id[1]],phi,'initial')
run_parallel <- function(index,fun) {
  result<-parallel::mclapply(index,fun,mc.cores=cores,mc.preschedule=FALSE,mc.set.seed=FALSE)
  if(any(vapply(result,inherits,logical(1),'try-error')))stop('A BayesPrism worker failed')
  result
}
cat('Initial fits',tag,nrow(jobs),'patients\n');flush.console()
run_parallel(seq_len(nrow(jobs)),function(i) {
  id<-jobs$id[i];path<-file.path(work,'initial',paste0(id,'.rds'))
  if(!file.exists(path)) {
    set.seed(42);z<-initial_gibbs_cpp(Xall[,id],phi)
    dimnames(z$Z_n)<-list(genes,axes);names(z$theta_n)<-axes;saveRDS(z,path)
  }
  z<-readRDS(path)
  stopifnot(identical(dimnames(z$Z_n),list(genes,axes)),max(abs(rowSums(z$Z_n)-Xall[,id]))<1e-6)
  TRUE
})
all_rows<-gene_rows<-list()
for(ds in c('TCGA','CPTAC')) {
  j<-jobs[jobs$dataset==ds,];ids<-j$id;N<-nrow(j);G<-length(genes);K<-length(axes)
  Z<-array(0,c(N,G,K),dimnames=list(ids,genes,axes))
  for(i in seq_len(N))Z[i,,]<-readRDS(file.path(work,'initial',paste0(ids[i],'.rds')))$Z_n
  psi_file<-file.path(work,'updated_references',paste0(ds,'_psi.rds'))
  if(file.exists(psi_file))psi<-readRDS(psi_file) else {
    ref<-new('refPhi',phi=phi,pseudo.min=1e-8);set.seed(42)
    psi<-BayesPrism:::updateReference(Z,ref,map=setNames(as.list(axes),axes),key='malignant',
                                     opt.control=BayesPrism:::valid.opt.control(list(n.cores=cores)))
    saveRDS(psi,psi_file)
  }
  rm(Z);gc()
  stopifnot(identical(rownames(psi@psi_mal),ids),identical(colnames(psi@psi_env),genes))
  updated<-rbind(malignant=psi@psi_mal[1,],psi@psi_env)[axes,,drop=FALSE]
  nonzero<-apply(updated,2,max)>0
  validation[[ds]]<-validate_sampler(Xall[nonzero,ids[1]],updated[,nonzero,drop=FALSE],paste0(ds,'_updated'))
  fwrite(rbindlist(validation),file.path(work,'sampler_validation.csv'))
  cat('Updated-reference fits',tag,ds,N,'patients\n');flush.console()
  result<-run_parallel(seq_len(N),function(i) {
    id<-ids[i];updated<-rbind(malignant=psi@psi_mal[i,],psi@psi_env)[axes,,drop=FALSE]
    nonzero<-apply(updated,2,max)>0
    stopifnot(all(Xall[!nonzero,id]==0),all(panel %in% genes[nonzero]))
    path<-file.path(work,'final',paste0(id,'.rds'))
    if(file.exists(path))r<-readRDS(path) else {
      set.seed(42);z<-initial_gibbs_cpp(Xall[nonzero,id],updated[,nonzero,drop=FALSE])
      dimnames(z$Z_n)<-list(genes[nonzero],axes)
      r<-list(theta_final=setNames(z$theta_n,axes),Z_panel=z$Z_n[panel,,drop=FALSE],
              mass_error=max(abs(rowSums(z$Z_n)-Xall[nonzero,id])))
      saveRDS(r,path)
    }
    stopifnot(r$mass_error<1e-6,max(abs(rowSums(r$Z_panel)-Xall[panel,id]))<1e-6,
              abs(sum(r$theta_final)-1)<1e-8)
    counts<-colSums(r$Z_panel);stopifnot(sum(counts)>0)
    row<-data.frame(j[rep(i,K),c('id','dataset','cohort','patient','subtype','group','evaluation_patient')],
                    axis=axes,theta_final=r$theta_final[axes],updated_count=counts,updated_pct=100*counts/sum(counts))
    gene<-if(ds=='TCGA' && j$evaluation_patient[i])data.frame(j[rep(i,length(panel)),c('id','dataset','cohort','patient','subtype','group')],gene=panel,r$Z_panel,check.names=FALSE) else NULL
    list(row=row,gene=gene)
  })
  all_rows[[ds]]<-rbindlist(lapply(result,'[[','row'))
  gene_rows[[ds]]<-rbindlist(lapply(result,'[[','gene'))
}
fwrite(rbindlist(all_rows),file.path(work,'patient_contributions_all_inferred.csv.gz'))
final<-rbindlist(all_rows);final<-final[evaluation_patient==TRUE]
fwrite(final,file.path(work,'patient_contributions.csv.gz'))
fwrite(rbindlist(gene_rows,fill=TRUE),file.path(work,'TCGA_gene_counts.csv.gz'))
writeLines(capture.output(sessionInfo()),file.path(work,'R_sessionInfo.txt'))
cat('Completed',tag,'evaluated patients:',length(unique(final$id)),'\n')
