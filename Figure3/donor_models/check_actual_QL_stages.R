P <- normalizePath(Sys.getenv("CLOCK_DATA_ROOT", unset=NA_character_), mustWork=TRUE)
project <- file.path(P,"joint_exc_20261118")
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])
lib <- dirname(normalizePath(script_path))
source(file.path(lib, "design.R"))
source(file.path(lib, "read_donor_counts.R"))
args <- commandArgs(trailingOnly=TRUE)
out <- if (length(args)) args[[1]] else file.path(project,"results","FOS_L5_ET")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
library(edgeR);library(data.table);setDTthreads(1)
md=fread(file.path(project,"results/donor_subtype_input.tsv"))

counts=read_donor_counts(project,md)

ids=which(md$subtype=="L5 ET")
X=design(md[ids],FALSE)
y=estimateDisp(calcNormFactors(DGEList(counts=counts[,ids,drop=FALSE])),X,robust=TRUE)
qfit=glmQLFit(y,X,robust=TRUE)
X0=X[,colnames(X)!="case",drop=FALSE]
base_phi=as.numeric(qfit$dispersion)
ave_q=as.numeric(qfit$average.ql.dispersion)
eff_phi=base_phi/ave_q
full_initial=glmFit(y,design=X,dispersion=base_phi)
null=glmFit(qfit$counts,design=X0,offset=qfit$offset,weights=qfit$weights,dispersion=eff_phi,prior.count=0)
k=match("FOS",rownames(y))
tab=list();i=0
for(z in c("initial_full","final_full","final_null")){
    fit=switch(z,initial_full=full_initial,final_full=qfit,final_null=null)
    phi=if(z=="initial_full")base_phi else eff_phi
    y1=as.numeric(y$counts[k,]);mu=as.numeric(fit$fitted.values[k,])
    recomputed=2*sum(dnbinom(y1,mu=y1,size=1/phi,log=TRUE)-dnbinom(y1,mu=mu,size=1/phi,log=TRUE))
    i=i+1;tab[[i]]=data.table(stage=z,edgeR=as.character(packageVersion("edgeR")),base_dispersion=base_phi,
                           average_QL_dispersion=ave_q,effective_NB_dispersion=phi,
                           failed=as.logical(fit$failed[k]),iterations=as.integer(fit$iter[k]),
                           stored_deviance=fit$deviance[k],ordinary_deviance_at_returned_means=recomputed,
                           all_genes=length(fit$deviance),n_genes_flagged_failed=sum(fit$failed,na.rm=TRUE))
}
ts=rbindlist(tab)
fwrite(ts,file.path(out,"L5_ET_FOS_actual_QL_stages.tsv"),sep="\t")
print(ts)
