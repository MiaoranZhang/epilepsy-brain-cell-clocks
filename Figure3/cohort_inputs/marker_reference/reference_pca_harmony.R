P <- normalizePath(Sys.getenv("CLOCK_DATA_ROOT", unset=NA_character_), mustWork=TRUE)
O <- file.path(P,'pooled_JUND_author_Exc_20261117/loo_umap_20261117')
library(Seurat);library(Matrix);library(data.table);library(harmony);library(uwot)
set.seed(20261117)
md<-as.data.frame(fread(file.path(O,'data/cells.tsv.gz')));rownames(md)<-md$cell_id
genes<-fread(file.path(O,'data/shared_genes.tsv'))$gene
stopifnot(nrow(md)==337006,length(genes)==16916,!anyDuplicated(md$cell_id))
par<-list(seed=20261117,n_cells=nrow(md),n_genes=length(genes),normalization='Seurat LogNormalize; 10,000 total counts over the shared feature space',hvg_method='vst',n_hvg=3000,n_pcs=50,embedding_pcs=30,harmony_variable='cohort',harmony_theta=2,harmony_max_iter=10,umap_neighbors=30,umap_min_dist=0.3,umap_spread=1,umap_metric='euclidean',umap_epochs=200,umap_threads=8,umap_sgd_threads=1,no_new_cell_qc_threshold=TRUE,no_new_gene_count_threshold=TRUE,all_cells_used_for_PCA_Harmony_UMAP=TRUE)
jsonlite::write_json(par,file.path(O,'provenance/embedding_parameters.json'),auto_unbox=TRUE,pretty=TRUE)

pca_path<-file.path(O,'data/PCs_all_cells.rds')
if(!file.exists(pca_path)){
 message('READ_COUNTS ',Sys.time())
 n_nnz<-as.numeric(file.info(file.path(O,'data/shared_counts_x.bin'))$size/4)
 x<-readBin(file.path(O,'data/shared_counts_x.bin'),what='numeric',n=n_nnz,size=4,endian='little')
 i<-readBin(file.path(O,'data/shared_counts_i.bin'),what='integer',n=n_nnz,size=4,endian='little')
 p<-readBin(file.path(O,'data/shared_counts_p.bin'),what='integer',n=nrow(md)+1,size=4,endian='little')
 mat<-new('dgCMatrix',x=x,i=i,p=p,Dim=as.integer(c(length(genes),nrow(md))),Dimnames=list(genes,md$cell_id))
 rm(x,i,p);gc()
 stopifnot(all(Matrix::colSums(mat)==md$shared_count_total))
 obj<-CreateSeuratObject(counts=mat,meta.data=md,min.cells=0,min.features=0,project='Author_Exc_3cohorts');rm(mat);gc()
 obj<-NormalizeData(obj,normalization.method='LogNormalize',scale.factor=10000,verbose=TRUE)
 obj<-FindVariableFeatures(obj,selection.method='vst',nfeatures=3000,verbose=TRUE)
 vf<-VariableFeatures(obj);fwrite(data.table(gene=vf),file.path(O,'provenance/visualization_variable_features.tsv'),sep='\t')
 message('SCALE ',Sys.time());obj<-ScaleData(obj,features=vf,verbose=TRUE)
 message('PCA ',Sys.time());obj<-RunPCA(obj,features=vf,npcs=50,seed.use=20261117,verbose=FALSE)
 pca<-Embeddings(obj,'pca');sdev<-Stdev(obj,'pca');stopifnot(nrow(pca)==nrow(md),identical(rownames(pca),md$cell_id))
 saveRDS(list(pca=pca,sdev=sdev,hvg=vf),pca_path);rm(obj);gc();message('PCA_COMPLETE ',Sys.time())
}else pca<-readRDS(pca_path)$pca

harm_path<-file.path(O,'data/Harmony_all_cells.rds')
if(!file.exists(harm_path)){
 message('HARMONY_START ',Sys.time())
 harm<-RunHarmony(data_mat=pca[,1:30,drop=FALSE],meta_data=md,vars_use='cohort',theta=2,max_iter=10,ncores=8,plot_convergence=FALSE,verbose=TRUE)
 stopifnot(nrow(harm)==nrow(md),ncol(harm)==30)
 rownames(harm)<-md$cell_id;saveRDS(harm,harm_path);message('HARMONY_COMPLETE ',Sys.time())
}else harm<-readRDS(harm_path)
