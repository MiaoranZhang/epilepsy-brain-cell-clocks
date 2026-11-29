"""Stream unchanged RNA, retaining all cells and genes; no detection/size filters.
Clustering is independent of disease and JUND. Marker evidence is descriptive.
"""
from pathlib import Path
import os
import json, time
import numpy as np,pandas as pd
from scipy import sparse as sp
P=Path(os.environ["CLOCK_DATA_ROOT"]).expanduser().resolve()/'pooled_JUND_author_Exc_20261117'
OLD=P/'loo_umap_20261117';O=P/'exc_annotation_20261118'
cluster_path=O/'results/clusters_res0.3.tsv.gz'
if not cluster_path.exists():
    raise FileNotFoundError(cluster_path)
md=pd.read_csv(OLD/'data/cells.tsv.gz',sep='\t')
cl=pd.read_csv(cluster_path,sep='\t',dtype={'cluster_id':str})
assert np.array_equal(md.cell_id,cl.cell_id)
md['cluster_id']=cl.cluster_id
genes=pd.Index(pd.read_csv(OLD/'data/shared_genes.tsv',sep='\t').gene)
inventory=pd.read_csv(O/'provenance/requested_marker_inventory.tsv',sep='\t')
requested=pd.Index(sorted(inventory.gene.unique()))
coverage=[]
for co in ['HVS','Hodge','HBCC']:
    gn=set(pd.read_csv(P/f'data/{co}_counts.tsv.gz',sep='\t',usecols=[0]).iloc[:,0].astype(str))
    for g in requested:coverage.append({'cohort':co,'gene':g,'assayed_in_source':g in gn,'in_shared_matrix':g in genes,'mapping_status':'existing traceable source feature mapping; exact feature name'})
pd.DataFrame(coverage).to_csv(O/'results/gene_measurability.tsv',sep='\t',index=False)
present=requested.intersection(genes,sort=False);positions=genes.get_indexer(present)
pd.DataFrame({'gene':present}).to_csv(O/'data/marker_genes.tsv',sep='\t',index=False)
cnt=np.lib.format.open_memmap(O/'data/marker_counts.npy',mode='w+',dtype='float32',shape=(len(md),len(present)))
norm=np.lib.format.open_memmap(O/'data/marker_log1p_CP10K.npy',mode='w+',dtype='float32',shape=cnt.shape)
ptr=np.memmap(OLD/'data/shared_counts_p.bin',dtype='<i4',mode='r')
dat=np.memmap(OLD/'data/shared_counts_x.bin',dtype='<f4',mode='r')
idx=np.memmap(OLD/'data/shared_counts_i.bin',dtype='<i4',mode='r')
cluster_levels=sorted(md.cluster_id.unique(),key=int);k=len(cluster_levels);n=len(md);g=len(genes)
ci=pd.Categorical(md.cluster_id,categories=cluster_levels).codes
cg=pd.Categorical(md.cohort+'__'+md.cluster_id)
di=pd.Categorical(md['sample']+'__C'+md.cluster_id)
sum_lin=np.zeros((k,g));sum_log=np.zeros((k,g));sum_det=np.zeros((k,g),dtype='int64')
cs_lin=np.zeros((len(cg.categories),g));cs_det=np.zeros_like(cs_lin)
for lo in range(0,n,4096):
 hi=min(n,lo+4096);a,b=int(ptr[lo]),int(ptr[hi])
 x=sp.csr_matrix((np.asarray(dat[a:b]),np.asarray(idx[a:b]),np.asarray(ptr[lo:hi+1])-a),shape=(hi-lo,g))
 assert np.allclose(np.asarray(x.sum(1)).ravel(),md.shared_count_total.values[lo:hi])
 raw=x[:,positions].toarray();cnt[lo:hi]=raw
 norm[lo:hi]=np.log1p(raw*1e4/md.shared_count_total.values[lo:hi,None])
 A=sp.csr_matrix((np.ones(hi-lo),(ci[lo:hi],np.arange(hi-lo))),shape=(k,hi-lo))
 C=sp.csr_matrix((np.ones(hi-lo),(cg.codes[lo:hi],np.arange(hi-lo))),shape=(len(cg.categories),hi-lo))
 det=x.copy();det.data=np.ones_like(det.data)
 sum_det+=(A@det).toarray().astype('int64');cs_det+=(C@det).toarray()
 z=x.multiply((1e4/md.shared_count_total.values[lo:hi])[:,None]).tocsr()
 sum_lin+=(A@z).toarray();cs_lin+=(C@z).toarray()
 z.data=np.log1p(z.data);sum_log+=(A@z).toarray()
 if lo%40960==0:print('STREAM',hi,'/',n,flush=True)
cnt.flush();norm.flush()
ncl=np.bincount(ci,minlength=k);ncg=np.bincount(cg.codes,minlength=len(cg.categories))
np.savez_compressed(O/'data/all_gene_cluster_summaries.npz',sum_linear=sum_lin,sum_log=sum_log,n_detected=sum_det,n_cells=ncl,genes=genes.values.astype(str),clusters=np.array(cluster_levels),cohort_clusters=np.array(cg.categories),cohort_sum_linear=cs_lin,cohort_n_detected=cs_det,cohort_n_cells=ncg)
out=[]
for j,c in enumerate(cluster_levels):
 mi=sum_lin[j]/ncl[j];mo=(sum_lin.sum(0)-sum_lin[j])/(n-ncl[j])
 pi=sum_det[j]/ncl[j];po=(sum_det.sum(0)-sum_det[j])/(n-ncl[j])
 out.append(pd.DataFrame({'cluster_id':c,'gene':genes,'n_assayed':ncl[j],'n_comparator_assayed':n-ncl[j],'mean_CP10K':mi,'mean_log1p_CP10K':sum_log[j]/ncl[j],'pct_in':pi*100,'pct_out':po*100,'delta_pct':(pi-po)*100,'log2FC_plus1':np.log2((mi+1)/(mo+1)),'expression_layer':'unintegrated RNA'}))
ev=pd.concat(out,ignore_index=True);ev.to_csv(O/'results/all_gene_cluster_evidence.tsv.gz',sep='\t',index=False)
ev[ev.gene.isin(requested)].to_csv(O/'results/requested_marker_cluster_evidence.tsv',sep='\t',index=False)
ev.sort_values(['cluster_id','delta_pct','log2FC_plus1'],ascending=[True,False,False]).groupby('cluster_id',sort=False).head(20).to_csv(O/'results/top20_descriptive_cluster_markers.tsv',sep='\t',index=False)
# Donor-by-cluster evidence for every measured requested marker, without n-cell gates.
A=sp.csr_matrix((np.ones(n),(di.codes,np.arange(n))),shape=(len(di.categories),n))
nd=np.bincount(di.codes,minlength=len(di.categories));sl=A@norm;sd=A@(cnt>0).astype(np.float32)
don=[]
for j,u in enumerate(di.categories):
 sample,c=u.rsplit('__C',1);co=sample.split('__')[0]
 don.append(pd.DataFrame({'sample':sample,'cohort':co,'cluster_id':c,'gene':present,'n_cells':nd[j],'mean_log1p_CP10K':sl[j]/nd[j],'pct_expressed':sd[j]*100/nd[j]}))
pd.concat(don,ignore_index=True).to_csv(O/'results/donor_cluster_marker_evidence.tsv.gz',sep='\t',index=False)
by=[]
for j,u in enumerate(cg.categories):
 co,c=u.split('__',1)
 by.append(pd.DataFrame({'cohort':co,'cluster_id':c,'gene':genes,'n_cells':ncg[j],'mean_CP10K':cs_lin[j]/ncg[j],'pct_expressed':cs_det[j]*100/ncg[j]}))
pd.concat(by,ignore_index=True).to_csv(O/'results/cohort_cluster_all_gene_evidence.tsv.gz',sep='\t',index=False)
# Co-detection diagnostics do not assign per-cell identities.
lookup={g:i for i,g in enumerate(present)}
def pos(g):return (cnt[:,lookup[g]]>0) if g in lookup else np.full(n,False)
comb={
 'neuronal_core':(pos('SNAP25')|pos('SYP'))&(pos('MAP2')|pos('RBFOX3')|pos('STMN2')|pos('TUBB3')),
 'GABA_core':(pos('GAD1')|pos('GAD2'))&pos('SLC32A1'),
 'oligo_core':pos('PLP1')&pos('MBP')&pos('MOG'),
 'astro_core':pos('AQP4')&pos('GJA1'),
 'OPC_core':pos('SOX10')&pos('PDGFRA'),
 'myeloid_core':pos('TYROBP')&pos('DOCK8'),
 'endothelial_core':pos('CLDN5')&pos('PECAM1')&pos('FLT1'),
 'Superficial_pair':pos('CUX2')&pos('LINC00507')}
comb['neuronal_and_SLC17A7']=comb['neuronal_core']&pos('SLC17A7')
ct=[]
for c in cluster_levels:
 keep=(md.cluster_id==c).values
 for name,v in comb.items():ct.append({'cluster_id':c,'program':name,'n_cells':int(keep.sum()),'n_codetected':int(v[keep].sum()),'pct_codetected':float(v[keep].mean()*100),'interpretation':'diagnostic only; not an identity threshold'})
pd.DataFrame(ct).to_csv(O/'results/cluster_codetection_diagnostics.tsv',sep='\t',index=False)
for field in ['author_subclass','author_fine_type','cohort','sample','region']:
 md.groupby(['cluster_id',field],observed=True).size().reset_index(name='n_cells').to_csv(O/f'results/cluster_by_{field}.tsv',sep='\t',index=False)
md['n_genes_detected_shared']=np.diff(ptr)
md.groupby('cluster_id').agg(n_cells=('cell_id','size'),n_donors=('sample','nunique'),n_cohorts=('cohort','nunique'),median_counts=('shared_count_total','median'),median_genes=('n_genes_detected_shared','median')).to_csv(O/'results/cluster_QC_donor_audit.tsv',sep='\t')
md.to_csv(O/'data/cells_clustered.tsv.gz',sep='\t',index=False)
(O/'provenance/evidence_parameters.json').write_text(json.dumps({'n_cells':n,'n_shared_genes':g,'n_clusters':k,'requested_genes':len(requested),'measured_shared_markers':len(present),'missing_shared_markers':requested.difference(present).tolist(),'no_expression_filter':True,'marker_rank':'top20 by difference in detection proportion, then descriptive log2 fold change; no P value used','fold_change':'log2((mean CP10K in cluster +1)/(mean CP10K outside cluster +1))','codetection':'raw count >0 is only a descriptive detection flag, not an annotation gate','no_reference_classifier_run':True},indent=2),encoding='utf-8')
print('EVIDENCE_COMPLETE',n,k,len(present),flush=True)
