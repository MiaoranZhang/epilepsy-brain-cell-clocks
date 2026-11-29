from pathlib import Path
import os
import json
import numpy as np,pandas as pd
from scipy import sparse as sp
O=Path(os.environ["CLOCK_DATA_ROOT"]).expanduser().resolve()/'pooled_JUND_author_Exc_20261117/exc_annotation_20261118';OLD=O.parent/'loo_umap_20261117'
md=pd.read_csv(O/'data/cells_clustered.tsv.gz',sep='\t',dtype={'cluster_id':str})
review=pd.read_csv(O/'results/cluster_annotation_review.tsv',sep='\t',dtype={'cluster_id':str})
assert review.cluster_id.is_unique and set(md.cluster_id)==set(review.cluster_id)
md=md.merge(review.drop(columns=['n_cells'],errors='ignore'),on='cluster_id',validate='many_to_one',sort=False)
md['annotation_basis']='cluster_inherited';md['annotation_unit_type']='cluster';md['annotation_unit_id']='Exc_C'+md.cluster_id
md['annotation_rulebook_version']='zmr-neuron-markers 1.3.0 + project cortex review v1'
md['confidence_scope']='cluster';md['independent_reference_mapping']='not_performed'
order=pd.read_csv(O/'provenance/subtype_palette.tsv',sep='\t').celltype_subtype.tolist()
summary=md.groupby('celltype_subtype').agg(n_cells=('cell_id','size'),n_donors=('sample','nunique'),n_cohorts=('cohort','nunique'),n_clusters=('cluster_id','nunique')).loc[order]
summary.to_csv(O/'results/subtype_summary.tsv',sep='\t')
md.groupby(['celltype_subtype','cohort','sample','group']).size().reset_index(name='n_cells').to_csv(O/'results/subtype_donor_cell_counts.tsv',sep='\t',index=False)
for field in ['author_subclass','author_fine_type','cohort','region']:
 md.groupby(['celltype_subtype',field]).size().reset_index(name='n_cells').to_csv(O/f'results/subtype_by_{field}.tsv',sep='\t',index=False)
z=np.load(O/'data/all_gene_cluster_summaries.npz');genes=pd.Index(z['genes']);clusters=list(z['clusters']);nc=z['n_cells'];s=z['sum_linear'];de=z['n_detected']
plot=pd.read_csv(O/'provenance/dotplot_marker_order.tsv',sep='\t');assert plot.gene.is_unique
mg=pd.Index(pd.read_csv(O/'data/review_marker_genes.tsv',sep='\t').gene)
expr=np.load(O/'data/review_marker_log1p_CP10K.npy',mmap_mode='r')
raw=np.load(O/'data/review_marker_counts.npy',mmap_mode='r')
assert set(plot.gene)<=set(genes)|set(mg)
def draw_table(identities,counts,sums,dets,out,cell_labels):
 ag=sp.csr_matrix((np.ones(len(md)),(pd.Categorical(cell_labels,categories=identities).codes,np.arange(len(md)))),shape=(len(identities),len(md)))
 av=np.full((len(identities),len(plot)),np.nan);pct=av.copy();ass=av.copy()
 for j,gene in enumerate(plot.gene):
  if gene in mg:
   x=expr[:,mg.get_loc(gene)];valid=np.isfinite(x);na=ag@valid.astype(float)
   with np.errstate(invalid='ignore',divide='ignore'):
    av[:,j]=(ag@np.nan_to_num(np.expm1(x)))/na;pct[:,j]=(ag@(x>0).astype(float))*100/na
   ass[:,j]=na
  else:
   gp=genes.get_loc(gene);av[:,j]=sums[:,gp]/counts;pct[:,j]=dets[:,gp]*100/counts;ass[:,j]=counts
 lg=np.log1p(av);sd=np.nanstd(lg,axis=0,ddof=1);scaled=np.divide(lg-np.nanmean(lg,axis=0),sd,out=np.zeros_like(lg),where=sd>0)
 scaled[ass==0]=np.nan
 scaled=np.clip(scaled,-2.5,2.5)
 rows=[]
 for j,ident in enumerate(identities):
  t=plot.copy();t['identity']=ident;t['n_cells']=counts[j];t['n_assayed']=ass[j];t['mean_CP10K']=av[j];t['pct_expressed']=pct[j];t['scaled_average']=scaled[j];rows.append(t)
 pd.concat(rows).to_csv(O/'results'/out,sep='\t',index=False)
draw_table(clusters,nc,s,de,'dotplot_clusters.tsv',md.cluster_id)
labels=review.set_index('cluster_id').loc[clusters,'celltype_subtype']
A=np.array([[int(v==t) for v in labels] for t in order])
draw_table(order,A@nc,A@s,A@de,'dotplot_subtypes.tsv',md.celltype_subtype)
