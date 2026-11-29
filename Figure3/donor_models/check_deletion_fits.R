P <- normalizePath(Sys.getenv("CLOCK_DATA_ROOT", unset=NA_character_), mustWork=TRUE)
project <- file.path(P,"joint_exc_20261118")
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])
lib <- dirname(normalizePath(script_path))
source(file.path(lib, "design.R"))
source(file.path(lib, "read_donor_counts.R"))
args <- commandArgs(trailingOnly=TRUE)
out <- if (length(args)) args[[1]] else file.path(project,"results","FOS_L5_ET")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
library(data.table);library(edgeR);setDTthreads(1)
md=fread(file.path(project,"results/donor_subtype_input.tsv"))
c0=read_donor_counts(project,md)
sel=which(md$subtype=="L5 ET");cc=c0[,sel,drop=FALSE];rm(c0);md=md[sel]

old=fread(file.path(project,"fosb_fos_donor_20261119/L5_ET_sensitivity.tsv"))[gene=="FOS"]
audit=function(mode){
    keep=if(mode=="omit_largest_FOS_donor") seq_len(nrow(md))!=which.max(cc["FOS",]) else md$cohort!=sub("^omit_","",mode)
    d=md[keep];X=design(d,FALSE);X0=X[,colnames(X)!="case",drop=FALSE]
    y=estimateDisp(calcNormFactors(DGEList(counts=cc[,keep,drop=FALSE])),X,robust=TRUE)
    fq=glmQLFit(y,X,robust=TRUE)
    fl=glmFit(y,X); a=glmQLFTest(fq,coef="case");b=glmLRT(fl,coef="case")
    k=match("FOS",rownames(y))
    z=list()
    for(m in c("QL","LRT")){
        f=if(m=="QL")fq else fl
        phi=if(m=="QL")f$dispersion/f$average.ql.dispersion else f$dispersion
        f0=glmFit(f$counts,X0,offset=f$offset,weights=f$weights,dispersion=phi,prior.count=0)
        pp=if(length(phi)==1)phi else phi[k]
        ev=function(ff){v=as.numeric(y$counts[k,]);mu=ff$fitted.values[k,];2*sum(dnbinom(v,mu=v,size=1/pp,log=TRUE)-dnbinom(v,mu=mu,size=1/pp,log=TRUE))}
        observed=if(m=="QL")a$table[k,] else b$table[k,]
        z[[m]]=data.table(mode=mode,test=m,n_case=sum(d$case),n_reference=sum(1-d$case),effective_dispersion=pp,
           full_failed=as.logical(f$failed[k]),null_failed=as.logical(f0$failed[k]),full_store=f$deviance[k],full_direct=ev(f),
           null_store=f0$deviance[k],null_direct=ev(f0),log2FC=observed$logFC,p=observed$PValue)
    }
    rbindlist(z)
}
modes=old[mode!="all"]$mode
tab=rbindlist(parallel::mclapply(modes,audit,mc.cores=3,mc.preschedule=FALSE))
stopifnot(nrow(tab)==10)
fwrite(tab,file.path(out,"L5_ET_FOS_deletion_fit_flags.tsv"),sep="\t")
print(tab)
