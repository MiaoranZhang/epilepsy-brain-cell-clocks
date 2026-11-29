P <- normalizePath(Sys.getenv("CLOCK_DATA_ROOT", unset=NA_character_), mustWork=TRUE)
O <- file.path(P,"joint_exc_20261118")
library(data.table);library(harmony);library(Seurat);library(uwot)
md<-fread(file.path(O,'data/cells.tsv.gz'));pc<-as.matrix(fread(file.path(O,'data/pc.tsv'),header=TRUE));stopifnot(nrow(pc)==357621,nrow(md)==nrow(pc))
set.seed(20261118);rownames(pc)<-md$cell_id
h<-RunHarmony(pc,meta_data=as.data.frame(md),vars_use='cohort',theta=2,max_iter=10,ncores=8,verbose=TRUE);rownames(h)<-md$cell_id
saveRDS(h,file.path(O,'data/joint_harmony.rds'),compress=FALSE)
g<-FindNeighbors(h,k.param=30,compute.SNN=TRUE,prune.SNN=1/15,nn.method='annoy',n.trees=50,annoy.metric='euclidean')
out<-md[,.(cell_id)]
for(res in c(.3)){
 z<-FindClusters(as.Graph(g$snn),resolution=res,algorithm=1,n.start=10,n.iter=10,random.seed=20261118,group.singletons=TRUE)
 stopifnot(identical(rownames(z),md$cell_id));out[[paste0('r',res)]]<-as.character(z[[1]])
 fwrite(out,file.path(O,'results/primary_clusters.tsv.gz'),sep='\t');message('CLUSTER_DONE ',res)
}
rm(g);gc();set.seed(20261118)
u<-uwot::umap(h,n_neighbors=30,min_dist=.3,metric='euclidean',init='pca',n_epochs=200,n_threads=8,n_sgd_threads=1,seed=20261118,verbose=TRUE)
stopifnot(all(is.finite(u)));fwrite(data.table(cell_id=md$cell_id,UMAP1=u[,1],UMAP2=u[,2]),file.path(O,'results/umap.tsv.gz'),sep='\t')
writeLines(capture.output(sessionInfo()),file.path(O,'results/session.txt'))
