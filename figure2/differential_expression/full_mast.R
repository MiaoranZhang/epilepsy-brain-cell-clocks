stopifnot(nzchar(Sys.getenv("CLOCK_DATA_ROOT")))
args <- commandArgs(TRUE)
co <- args[1]; ct <- args[2]; workers <- as.integer(args[3])
root <- Sys.getenv("CLOCK_DATA_ROOT")
base <- file.path(root,"tf_clock_20261117")
out <- file.path(root,"full_nuclei_fig123_20261123")

suppressPackageStartupMessages({library(MAST);library(Matrix);library(data.table)})
stopifnot(as.character(packageVersion("MAST"))=="1.16.0");setDTthreads(1)
key <- paste(co,ct,sep="_"); source_dir <- file.path(base,"data",key)
dest <- file.path(out,"results"); parts <- file.path(out,"parts",key)
dir.create(parts,recursive=TRUE,showWarnings=FALSE);dir.create(dest,showWarnings=FALSE)
m <- as.data.frame(fread(file.path(source_dir,"cells.tsv")));rownames(m)<-m$cell_id
m$gender<-factor(m$sex);m$cngeneson<-as.numeric(scale(m$n_genes));m$cond<-m$case
form<-~cond+age+gender+cngeneson
x<-as(readMM(gzfile(file.path(source_dir,"expression.mtx.gz"))),"CsparseMatrix")
rownames(x)<-fread(file.path(source_dir,"genes.tsv"))$gene;colnames(x)<-m$cell_id
stopifnot(ncol(x)==nrow(m),!anyDuplicated(m$cell_id),!anyNA(m[,c("donor","case","age","gender","n_genes")]), length(unique(m$case))==2)
ctrl<-x[,m$case==0,drop=FALSE]
fwrite(data.table(gene=rownames(x),cohort=co,cell_type=ct,mean_log1p=Matrix::rowMeans(ctrl),detection=Matrix::rowMeans(ctrl>0)),file.path(dest,paste0("control_",key,".tsv")),sep="\t")
fwrite(as.data.table(m)[,.N,by=.(donor,case)],file.path(dest,paste0("counts_",key,".tsv")),sep="\t")
x<-drop0(x[Matrix::rowSums(x)>0,,drop=FALSE])
# MAST 1.16 H0 MLE: compute a single empirical prior over the entire fitted family.
# Chunking only genes leaves every nucleus in every fit.
n<-Matrix::rowSums(x>0); ss<-Matrix::rowSums(x^2)-Matrix::rowSums(x)^2/n
ok<-n>1 & ss>0
fn<-MAST:::getMarginalHyperLikelihood(n[ok]-1,ss[ok],deriv=FALSE)
gr<-MAST:::getMarginalHyperLikelihood(n[ok]-1,ss[ok],deriv=TRUE)
op<-optim(c(a0=1,b0=1),fn,gr=gr,method="L-BFGS",lower=.001,upper=Inf,control=list(fnscale=-1))
stopifnot(op$convergence==0)
chunks<-split(seq_len(nrow(x)),cut(seq_len(nrow(x)),ceiling(nrow(x)/45),labels=FALSE))
run<-function(i){
 path<-file.path(parts,sprintf("%04d.tsv",i));if(file.exists(path))return(path)
 ids<-chunks[[i]];mat<-as.matrix(x[ids,,drop=FALSE]);gs<-rownames(mat)
 obj<-FromMatrix(mat,cData=m,fData=data.frame(primerid=gs,row.names=gs))
 lm<-new("BayesGLMlike",design=colData(obj),formula=form,priorVar=unname(op$par[2]/op$par[1]),priorDOF=unname(2*op$par[1]))
 fit<-zlm(sca=obj,LMlike=lm,parallel=FALSE)
 dt<-summary(fit,doLRT="cond")$datatable[contrast=="cond"]
 a<-merge(dt[component=="H",.(gene=primerid,p=get("Pr(>Chisq)"))],dt[component=="logFC",.(gene=primerid,coef,z)],by="gene",all=TRUE)
 fwrite(a,paste0(path,".tmp"),sep="\t");stopifnot(file.rename(paste0(path,".tmp"),path));path
}
res<-parallel::mclapply(seq_along(chunks),run,mc.cores=workers,mc.preschedule=FALSE)
stopifnot(all(vapply(res,function(u)is.character(u)&&length(u)==1 && file.exists(u),logical(1))))
v<-rbindlist(lapply(res,fread,select=c("gene","p","coef","z")));stopifnot(!anyDuplicated(v$gene))
fam<-fread(file.path(base,"provenance/fixed_gene_families.tsv"))[cell_type==ct]
tab<-merge(fam,v,by="gene",all.x=TRUE);tab[,q_family:=p.adjust(fifelse(is.na(p),1,p),"BH"),by=family];tab[is.na(p),q_family:=NA_real_]
tab[,cohort:=co];tab[,n_cells:=nrow(m)];tab[,n_donors:=length(unique(m$donor))]
fwrite(tab,file.path(dest,paste0("MAST_",key,".tsv")),sep="\t")
