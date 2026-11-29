P <- normalizePath(Sys.getenv("CLOCK_DATA_ROOT", unset=NA_character_), mustWork=TRUE)
O <- file.path(P,"pooled_JUND_author_Exc_20261117")
library(data.table)
counts<-list();meta<-list()
for(co in c('HVS','Hodge','HBCC')){
 x<-read.delim(gzfile(file.path(O,'data',paste0(co,'_counts.tsv.gz'))),row.names=1,check.names=FALSE)
 md<-as.data.frame(fread(file.path(O,'data',paste0(co,'_donors.tsv'))));rownames(md)<-paste0(co,'__',md$donor)
 x<-as.matrix(x[,md$donor,drop=FALSE]);colnames(x)<-rownames(md)
 stopifnot(!anyNA(x),all(x>=0),all(x==round(x)),!anyDuplicated(rownames(x)),!anyDuplicated(colnames(x)))
 counts[[co]]<-x;meta[[co]]<-md
}
md<-as.data.frame(rbindlist(unname(meta),use.names=TRUE,fill=TRUE));rownames(md)<-paste0(md$cohort,'__',md$donor)
md$indication[md$cohort=='Hodge' & (is.na(md$indication)|md$indication=='')]<-'Non-epileptic postmortem control'
md$sex<-factor(md$sex,levels=c('F','M'));md$cohort<-factor(md$cohort,levels=c('HVS','Hodge','HBCC'))
fwrite(as.data.table(md,keep.rownames='sample'),file.path(O,'provenance/all_aggregate_donors.tsv'),sep='\t')
