P <- normalizePath(Sys.getenv("CLOCK_DATA_ROOT", unset=NA_character_), mustWork=TRUE)
project <- file.path(P,"joint_exc_20261118")
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])
lib <- dirname(normalizePath(script_path))
source(file.path(lib, "design.R"))
source(file.path(lib, "read_donor_counts.R"))
args <- commandArgs(trailingOnly=TRUE)
out <- if (length(args)) args[[1]] else file.path(project,"results","FOS_L5_ET")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
library(edgeR);library(data.table)
meta <- fread(file.path(project,"results/donor_subtype_input.tsv"))[subtype=="L5 ET"]
d <- fread(file.path(out,"L5_ET_FOS_donor_summary.tsv"));stopifnot(identical(d$sample,meta$sample))
s <- fread(file.path(out,"L5_ET_FOS_input_and_dispersion.tsv"))
yy <- matrix(d$FOS,nrow=1,dimnames=list("FOS",d$sample));of <- log(d$library_size*d$TMM)
X <- design(meta,FALSE)
a=list();u=list()
for(phi in c(s$QL_NB_min,s$tagwise)){
  for (model in c("full","null")){
    xmat <- if(model=="full") X else X[,colnames(X)!="case",drop=FALSE]
    for(iter in c(250,2000)){
        fit=glmFit(yy, xmat, dispersion=phi, offset=of, maxit=iter)
        mu=as.numeric(fit$fitted.values);v=as.numeric(yy);size=1/phi
        edge=as.numeric(edgeR::nbinomUnitDeviance(v,mu,phi))
        direct=2*(dnbinom(v,mu=v,size=size,log=TRUE)-dnbinom(v,mu=mu,size=size,log=TRUE))
        u[[length(u)+1]]=data.table(phi=phi,model=model,maxit=iter,sample=d$sample,y=v,mu=mu,
                                   edgeR_unit_deviance=edge,ordinary_NB_unit_deviance=direct)
        a[[length(a)+1]]=data.table(phi=phi,model=model,maxit=iter,iterations=fit$iter,failed=fit$failed,
                                   stored_deviance=fit$deviance,edgeR_unit_sum=sum(edge),
                                   NB_deviance_at_edgeR_means=sum(direct),largest_unit_difference=max(abs(edge-direct)),
                                   reported_case_log2FC=if(model=="full")fit$coefficients[1,"case"]/log(2) else NA_real_)
    }
  }
}
fwrite(rbindlist(a),file.path(out,"L5_ET_FOS_edgeR_deviance_audit.tsv"),sep="\t")
fwrite(rbindlist(u),file.path(out,"L5_ET_FOS_unit_deviance.tsv"),sep="\t");print(rbindlist(a))
