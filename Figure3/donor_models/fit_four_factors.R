P <- normalizePath(Sys.getenv("CLOCK_DATA_ROOT", unset=NA_character_), mustWork=TRUE)
O <- file.path(P,"joint_exc_20261118")
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])
code_dir <- dirname(normalizePath(script_path, mustWork=TRUE))
project <- O
out <- file.path(O,"results")
library(data.table)
library(edgeR)
setDTthreads(1)
md <- fread(file.path(project,"results/donor_subtype_input.tsv"))
source(file.path(code_dir,"read_donor_counts.R"))
counts <- read_donor_counts(project,md)
source(file.path(code_dir,"design.R"))
genes <- c("FOS","FOSB","JUND","JUNB")
lookup <- fread(file.path(out, "target_primary.tsv"))
in_F <- unique(lookup[!is.na(q_joint) & q_joint<0.05,gene])
stopifnot(length(in_F)==32,all(in_F %in% rownames(counts)))
stopifnot(uniqueN(md$sample)==206L,uniqueN(md$subtype)==9L,
          all(md[,.(n=uniqueN(sample)),by=donor]$n==1),all(md$n_cells>0),
          all(md$case %in% 0:1))
test_subtype <- function(sub) {
    ix <- which(md$subtype==sub)
    d <- md[ix]
    stopifnot(!anyDuplicated(d$donor))
    available <- genes %in% rownames(counts)
    raw <- matrix(NA_real_,nrow=length(genes),ncol=length(ix),dimnames=list(genes,NULL))
    raw[available,] <- counts[genes[available],ix,drop=FALSE]
    cas <- d$case==1
    ref <- d$case==0
    ans <- data.table(gene=genes,subtype=sub,n_case=sum(cas),n_reference=sum(ref),
                      n_nuclei_case=sum(d$n_cells[cas]),n_nuclei_reference=sum(d$n_cells[ref]),
                      cases_nonzero=rowSums(raw[,cas,drop=FALSE]>0),refs_nonzero=rowSums(raw[,ref,drop=FALSE]>0),
                      total_count_case=rowSums(raw[,cas,drop=FALSE]),total_count_reference=rowSums(raw[,ref,drop=FALSE]),
                      max_case_count_share=apply(raw[,cas,drop=FALSE],1,function(x) if(isTRUE(sum(x)>0)) max(x)/sum(x) else NA_real_),
                      max_reference_count_share=apply(raw[,ref,drop=FALSE],1,function(x) if(isTRUE(sum(x)>0)) max(x)/sum(x) else NA_real_),
                      log2FC=NA_real_,p=NA_real_,QL_F=NA_real_,model=NA_character_,
                      residual_df=NA_real_,estimable=FALSE,status="case contrast not estimable")
    X <- design(d,FALSE)
    stopifnot(!is.null(X)) # All nine archived full-cohort case contrasts have full rank.
    y <- calcNormFactors(DGEList(counts=counts[,ix,drop=FALSE]),method="TMM")
    y <- estimateDisp(y,X,robust=TRUE)
    fit <- glmQLFit(y,X,robust=TRUE)
    qtest <- glmQLFTest(fit,coef="case")
    result <- qtest$table[genes,,drop=FALSE]
    # glmLRT inside glmQLFTest uses the dispersion of the final v4 nonlegacy
    # NB fit. glmQLFit puts the original dispersion back into fit$dispersion.
    phi <- fit$dispersion/fit$average.ql.dispersion
    stopifnot(length(phi)==1L,packageVersion("edgeR")==package_version("4.4.2"))
    null <- glmFit(fit$counts,design=X[,colnames(X)!="case",drop=FALSE],offset=fit$offset,
                   weights=fit$weights,dispersion=phi,prior.count=0)
    stopifnot(!is.null(fit$failed),!is.null(null$failed))
    aa <- unique(c(genes[available],in_F))
    rr <- match(aa,rownames(fit$counts))
    dev <- function(f){
        w <- if(is.null(f$weights)) NULL else as.matrix(f$weights)[rr,,drop=FALSE]
        as.numeric(nbinomDeviance(f$counts[rr,,drop=FALSE],f$fitted.values[rr,,drop=FALSE],dispersion=phi,weights=w))
    }
    qc <- data.table(subtype=sub,gene=aa,in_E=aa %in% genes,in_F=aa %in% in_F,actual_NB_dispersion=phi,
                     full_failed=as.logical(fit$failed[rr]),null_failed=as.logical(null$failed[rr]),
                     full_iter=fit$iter[rr],null_iter=null$iter[rr],full_stored=fit$deviance[rr],
                     full_recomputed=dev(fit),null_stored=null$deviance[rr],null_recomputed=dev(null),
                     software_p=qtest$table$PValue[rr])
    qc[,full_delta:=full_stored-full_recomputed];qc[,null_delta:=null_stored-null_recomputed]
    qc[,stored_lr:=null_stored-full_stored];qc[,recomputed_lr:=null_recomputed-full_recomputed]
    stopifnot(max(abs(qc$stored_lr-as.numeric(qtest$table$F[rr]*fit$s2.post[rr])))<1e-5)
    # Floating-point consistency check on unadjusted NB deviances, independent of gene abundance.
    qc[,full_deviance_agrees:=abs(full_delta)<=1e-7*pmax(1,abs(full_stored),abs(full_recomputed))]
    qc[,null_deviance_agrees:=abs(null_delta)<=1e-7*pmax(1,abs(null_stored),abs(null_recomputed))]
    qc[,fit_verified:=!full_failed & !null_failed & full_deviance_agrees & null_deviance_agrees]
    ans[,model:=paste(colnames(X),collapse=" + ")]
    ans[,residual_df:=nrow(X)-ncol(X)]
    ok <- available & rowSums(raw)>0 & is.finite(result$PValue) & is.finite(result$logFC)
    ans[ok,`:=`(log2FC=result$logFC[ok],p=result$PValue[ok],QL_F=result$F[ok],estimable=TRUE,status="estimated")]
    ans[!ok,status:="no count information or nonfinite model result"]
    ans[!available,status:="gene unavailable in four-cohort shared feature matrix"]
    list(results=ans,diagnostics=qc)
}
parts <- parallel::mclapply(sort(unique(md$subtype)),test_subtype,mc.cores=if (.Platform$OS.type=="windows") 1L else 9L)
stopifnot(all(vapply(parts,function(x)is.list(x)&&is.data.table(x$results),logical(1))))
res <- rbindlist(lapply(parts,"[[","results"))
qc <- rbindlist(lapply(parts,"[[","diagnostics"))
fwrite(qc,file.path(out,"primary_fit_diagnostics.tsv"),sep="\t",na="NA")
res <- merge(res,qc[in_E==TRUE,.(gene,subtype,full_failed,null_failed,full_deviance_agrees,null_deviance_agrees,fit_verified)],
             by=c("gene","subtype"),all.x=TRUE,sort=FALSE)
stopifnot(nrow(res)==36L,!anyDuplicated(res[,.(gene,subtype)]))
res[,q_36:=p.adjust(p,method="BH",n=36L)]
res[,p_verified:=fifelse(fit_verified %in% TRUE,p,NA_real_)]
res[,q_36_verified:=p.adjust(p_verified,method="BH",n=36L)]
res[fit_verified %in% FALSE,status:="NB fit failed numerical audit; software output retained"]
setcolorder(res,c("gene","subtype","log2FC","p","q_36","estimable","status"))
fwrite(res,file.path(out,"TF36.tsv"),sep="\t",na="NA")
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
print(res[q_36<0.05,.(gene,subtype,log2FC,p,q_36,cases_nonzero,refs_nonzero)])
