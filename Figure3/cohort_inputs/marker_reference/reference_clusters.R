P <- normalizePath(Sys.getenv("CLOCK_DATA_ROOT", unset=NA_character_), mustWork=TRUE)
BASE <- file.path(P,'pooled_JUND_author_Exc_20261117')
OLD <- file.path(BASE,'loo_umap_20261117')
O <- file.path(BASE,'exc_annotation_20261118')
for(d in c('data','results','figures','reports','provenance','logs','scripts')) dir.create(file.path(O,d),recursive=TRUE,showWarnings=FALSE)
suppressPackageStartupMessages({library(Seurat);library(Matrix);library(data.table)})
md <- fread(file.path(OLD,'data/cells.tsv.gz'))
emb <- readRDS(file.path(OLD,'data/Harmony_all_cells.rds'))
stopifnot(nrow(emb)==337006,ncol(emb)==30,identical(rownames(emb),md$cell_id))
params <- list(analysis_version='exc_annotation_20261118',rulebook='zmr-neuron-markers 1.3.0',n_cells=nrow(md),no_new_cell_filter=TRUE,no_new_gene_count_filter=TRUE,embedding='Existing Harmony 30 dimensions; cohort correction only',input_embedding=normalizePath(file.path(OLD,'data/Harmony_all_cells.rds')),graph='Seurat FindNeighbors default Annoy Euclidean SNN',k_param=30,prune_SNN=1/15,n_trees=50,algorithm=1,main_resolution=0.3,diagnostic_resolutions=c(0.2,0.5),seed=20261118,n_start=10,n_iter=10,group_singletons=TRUE,template='zmr-figure/scripts/seurat-backbone-template.R; k=30 and resolution=0.3',identity_expression='Unintegrated RNA; log1p CP10K with original shared-space library denominators',disease_labels_used_for_clustering=FALSE,annotation_unit='formal graph cluster',author_annotations_used_as='contextual annotation support, not independent validation')
jsonlite::write_json(params,file.path(O,'provenance/analysis_parameters.json'),pretty=TRUE,auto_unbox=TRUE)
gp <- file.path(O,'data/Exc_SNN.rds')
if(file.exists(gp)) gr <- readRDS(gp) else {
 set.seed(20261118);message('NEIGHBORS_START ',Sys.time())
 nb <- FindNeighbors(emb,k.param=30,compute.SNN=TRUE,prune.SNN=1/15,nn.method='annoy',n.trees=50,annoy.metric='euclidean',verbose=TRUE)
 gr <- as.Graph(nb$snn);saveRDS(gr,gp,compress=FALSE);rm(nb);gc()
 message('NEIGHBORS_DONE ',Sys.time())
}
args <- commandArgs(trailingOnly=TRUE)
resolutions <- if(length(args)) as.numeric(args) else 0.3
for(res in resolutions){
 out <- file.path(O,'results',paste0('clusters_res',res,'.tsv.gz'))
 if(file.exists(out))next
 message('CLUSTER_START ',res,' ',Sys.time())
 z <- FindClusters(gr,resolution=res,algorithm=1,n.start=10,n.iter=10,random.seed=20261118,group.singletons=TRUE,verbose=TRUE)
 stopifnot(nrow(z)==nrow(md),identical(rownames(z),md$cell_id))
 ans <- data.table(cell_id=rownames(z),cluster_id=as.character(z[[1]]))
 fwrite(ans,out,sep='\t');fwrite(ans[,.N,by=cluster_id],file.path(O,'results',paste0('cluster_sizes_res',res,'.tsv')),sep='\t')
 message('CLUSTER_DONE ',res,' k=',uniqueN(ans$cluster_id),' ',Sys.time())
}
writeLines(capture.output(sessionInfo()),file.path(O,'provenance/clustering_R_session.txt'))
message('CLUSTERING_COMPLETE ',Sys.time())
