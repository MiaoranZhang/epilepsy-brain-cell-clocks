stopifnot(nzchar(Sys.getenv("CLOCK_DATA_ROOT")))
P <- Sys.getenv("CLOCK_DATA_ROOT"); O<-file.path(P,'tf_clock_20261117')
library(MAST);library(Matrix);library(data.table)
stopifnot(as.character(packageVersion('MAST'))=='1.16.0');options(mc.cores=16)
families<-fread(file.path(O,'provenance/fixed_gene_families.tsv'))
cts<-'Excitatory_Neurons'
bh<-function(p){z<-p;z[is.na(z)]<-1;q<-p.adjust(z,'BH');q[is.na(p)]<-NA;q}
expand_family<-function(tab,ct){
 out<-merge(families[cell_type==ct],tab,by='gene',all.x=TRUE)
 out[,q_family:=bh(p),by=family];out
}
mast_test<-function(x,meta,co,ct,term='age'){
 # Author scRNA-seq/04_age_degs.R: seed 2024, max 400 cells per donor.
 set.seed(2024); groups<-split(seq_len(nrow(meta)),factor(meta$donor));ix<-sort(unlist(lapply(groups,function(v)if(length(v)>400)sample(v,400) else v)))
 x<-x[,ix,drop=FALSE];m<-as.data.frame(meta[ix]);rownames(m)<-m$cell_id
 m$gender<-factor(m$sex);m$cngeneson<-as.numeric(scale(m$n_genes));m$cond<-m[[term]]
 keep<-Matrix::rowSums(x)>0;x<-as.matrix(x[keep,,drop=FALSE]);colnames(x)<-m$cell_id
 fd<-data.frame(primerid=rownames(x),row.names=rownames(x))
 obj<-FromMatrix(x,cData=m,fData=fd)
 form<-~cond+gender+cngeneson
 cat('MAST_START',co,ct,ncol(x),nrow(x),'\n');flush.console()
 z<-zlm(form,obj,parallel=TRUE)
 dt<-summary(z,doLRT='cond')$datatable
 pp<-dt[contrast=='cond' & component=='H',.(gene=primerid,p=`Pr(>Chisq)`)]
 cc<-dt[contrast=='cond' & component=='logFC',.(gene=primerid,coef=coef,z=z)]
 out<-expand_family(merge(pp,cc,by='gene',all=TRUE),ct)
 out[,`:=`(cohort=co,method='MAST_1.16.0_author_400_per_donor',contrast=term,n_cells=ncol(x),n_donors=nrow(unique(m['donor'])))]
 fwrite(out,file.path(O,'results',paste0('MAST_',co,'_',ct,'.tsv')),sep='\t')
 fwrite(as.data.table(m),file.path(O,'provenance',paste0('MAST_cells_',co,'_',ct,'.tsv.gz')),sep='\t')
 cat('MAST_DONE',co,ct,'\n');flush.console()
}
# Healthy reference age association follows the author's age formula.
if(any(!file.exists(file.path(O,'results',paste0('MAST_Healthy_',cts,'.tsv'))))){
 obj<-readRDS(file.path(P,'resources/brain_clock/training_data_so_final.rds'))
 ref<-fread(file.path(P,'metadata/healthy_reference_groups.tsv'))
 for(ct in cts){
  if(file.exists(file.path(O,'results',paste0('MAST_Healthy_',ct,'.tsv'))))next
  ix<-which(obj@meta.data$cell_type==gsub('_',' ',ct,fixed=TRUE));m<-obj@meta.data[ix,];allx<-obj@assays$RNA@data[,ix,drop=FALSE]
  rmdata<-ref[clock_cell_type==ct];mm<-rmdata[match(m$sample_id,rmdata$sample_id)]
  md<-data.table(cell_id=rownames(m),donor=m$sample_id,age=mm$age,sex=mm$sex,n_genes=Matrix::colSums(allx>0))
  gs<-intersect(families[cell_type==ct]$gene,rownames(allx));mast_test(allx[gs,,drop=FALSE],md,'Healthy',ct,'age')
 }
 rm(obj);gc()
}
