P <- normalizePath(Sys.getenv("CLOCK_DATA_ROOT", unset=NA_character_), mustWork=TRUE)
project <- file.path(P,"joint_exc_20261118")
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])
lib <- dirname(normalizePath(script_path))
source(file.path(lib, "design.R"))
source(file.path(lib, "read_donor_counts.R"))
args <- commandArgs(trailingOnly=TRUE)
out <- if (length(args)) args[[1]] else file.path(project,"results","FOS_L5_ET")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
library(edgeR)
library(data.table)
setDTthreads(1)
stopifnot(packageVersion("edgeR")=="4.4.2")
md <- fread(file.path(project,"results/donor_subtype_input.tsv"))

allcounts <- read_donor_counts(project,md)

use <- which(md$subtype=="L5 ET")
d <- md[use]
counts <- allcounts[,use,drop=FALSE]
rm(allcounts)
stopifnot(nrow(d)==139, sum(d$n_cells)==820,sum(d$case)==51, length(unique(d$sample))==139)
X <- design(d,FALSE)
stopifnot(qr(X)$rank==ncol(X),all(X[,"case"]==d$case),ncol(X)==10)
y <- calcNormFactors(DGEList(counts=counts),method="TMM")
y <- estimateDisp(y,X,robust=TRUE)
idx <- match("FOS",rownames(counts))
geneval <- function(x) {
   if(is.null(x))return(NA_real_)
   if(is.matrix(x))return(as.numeric(x[idx,1]))
   if(length(x)==1)return(as.numeric(x))
   if(length(x)==nrow(counts))return(as.numeric(x[idx]))
   stop("Unexpected dimensions: ",paste(dim(x),collapse="x")," length=",length(x))
}
qfit <- glmQLFit(y,X,robust=TRUE)
default_ql <- glmQLFTest(qfit,coef="case")
nfit <- glmFit(y,X)
default_lrt <- glmLRT(nfit,coef="case")
matched_lrt <- glmLRT(qfit,coef="case")
nqfit <- glmFit(y,X,dispersion=qfit$dispersion)
explicit_lrt <- glmLRT(nqfit,coef="case")
tqfit <- glmQLFit(y,X,dispersion=nfit$dispersion,robust=TRUE)
tag_ql <- glmQLFTest(tqfit,coef="case")
tag_ql_lrt <- glmLRT(tqfit,coef="case")
one <- function(mode,fit,test){
   row <- test$table[idx,];stat <- if ("F" %in% names(row)) row$F else row$LR
   data.table(test=mode,log2FC=row$logFC,statistic=stat,p=row$PValue,
              NB_dispersion=geneval(fit$dispersion),QL_posterior_scale=geneval(fit$s2.post),
              df_residual=geneval(fit$df.residual),df_adjusted=geneval(fit$df.residual.adj),
              df_prior=geneval(fit$df.prior),df_total=geneval(test$df.total),
              residual_deviance=geneval(fit$deviance))
}
tests <- rbindlist(list(one("QLF_default",qfit,default_ql),one("LRT_default",nfit,default_lrt),
                        one("LRT_on_default_QL_fit",qfit,matched_lrt),one("LRT_explicit_QL_dispersion",nqfit,explicit_lrt),
                        one("QLF_explicit_NB_dispersion",tqfit,tag_ql),one("LRT_on_explicit_NB_QL_fit",tqfit,tag_ql_lrt)))
test_formals <- names(formals(glmQLFTest))
if("poisson.bound" %in% test_formals){
    for(bound in c(TRUE,FALSE)){
        tests <- rbind(tests,one(paste0("QLF_poisson_bound_",bound),qfit,
                                 glmQLFTest(qfit,coef="case",poisson.bound=bound)))
    }
}
fwrite(tests,file.path(out,"L5_ET_FOS_matched_estimators.tsv"),sep="\t")
stats <- data.table(gene="FOS",n_genes=nrow(counts),n_donors=ncol(counts),
                    cases=sum(d$case),references=sum(1-d$case),nuclei=sum(d$n_cells),
                    nonzero_case=sum(counts[idx,d$case==1]>0),nonzero_control=sum(counts[idx,d$case==0]>0),
                    case_counts=sum(counts[idx,d$case==1]),ref_counts=sum(counts[idx,d$case==0]),
                    max_case_counts=max(counts[idx,d$case==1]),max_case_sample=d$sample[which.max(counts[idx,])],
                    common=y$common.dispersion,trended=geneval(y$trended.dispersion),tagwise=geneval(y$tagwise.dispersion),
                    min_TMM=min(y$samples$norm.factors),max_TMM=max(y$samples$norm.factors),
                    QL_NB_min=min(qfit$dispersion), QL_NB_max=max(qfit$dispersion),
                    QL_default_call=deparse(substitute(glmQLFit(y,X,robust=TRUE))),
                    same_design=identical(qfit$design,nfit$design),
                    same_offsets=isTRUE(all.equal(as.matrix(qfit$offset),as.matrix(nfit$offset))),
                    same_counts=identical(qfit$counts,nfit$counts),
                    case_design=paste(colnames(X),collapse=" + "))
stopifnot(stats$same_design,stats$same_offsets,stats$same_counts)
fwrite(stats,file.path(out,"L5_ET_FOS_input_and_dispersion.tsv"),sep="\t")
previous <- fread(file.path(project,"fosb_fos_donor_20261119/L5_ET_sensitivity.tsv"))[mode=="all" & gene=="FOS"]
stopifnot(abs(tests[test=="QLF_default"]$log2FC-previous$log2FC)<1e-6,
          abs(log(tests[test=="QLF_default"]$p/previous$p))<1e-4,
          abs(tests[test=="LRT_default"]$p-previous$LRT_p)<1e-6)
writeLines(capture.output({print(edgeR:::glmQLFit.DGEList); print(edgeR:::glmFit.DGEList); print(edgeR::glmQLFTest); print(sessionInfo())}),file.path(out,"edgeR_defaults_session.txt"))
fwrite(data.table(sample=d$sample,cohort=d$cohort,case=d$case,nuclei=d$n_cells,FOS=as.numeric(counts[idx,]),
                 library_size=y$samples$lib.size,TMM=y$samples$norm.factors,
                 QL_fitted=as.numeric(qfit$fitted.values[idx,]),NB_default_fitted=as.numeric(nfit$fitted.values[idx,])),
       file.path(out,"L5_ET_FOS_donor_summary.tsv"),sep="\t")
print(tests)
