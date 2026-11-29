"""Recover markers lost by shared-feature intersection; never impute missing RNA.
CCN2 / historical CTGF is resolved by ENSG00000118523; other names exact.
"""
from pathlib import Path
import os
import json
import numpy as np,pandas as pd,h5py
from scipy import sparse as sp
from anndata.io import read_elem
P=Path(os.environ["CLOCK_DATA_ROOT"]).expanduser().resolve();BASE=P/'pooled_JUND_author_Exc_20261117';O=BASE/'exc_annotation_20261118'
md=pd.read_csv(O/'data/cells_clustered.tsv.gz',sep='\t',dtype={'cluster_id':str})
inv=pd.read_csv(O/'provenance/requested_marker_inventory.tsv',sep='\t')
requested=pd.Index(sorted(set(inv.gene.replace({'CTGF':'CCN2'}))))
oldgenes=pd.Index(pd.read_csv(O/'data/marker_genes.tsv',sep='\t').gene)
old=np.load(O/'data/marker_counts.npy',mmap_mode='r')
raw=np.lib.format.open_memmap(O/'data/review_marker_counts.npy',mode='w+',dtype='float32',shape=(len(md),len(requested)));raw[:]=np.nan
for g in requested.intersection(oldgenes):raw[:,requested.get_loc(g)]=old[:,oldgenes.get_loc(g)]
extra=requested.difference(oldgenes)
aliases=pd.read_csv(P/'metadata/GSE190452_clock_gene_name_mapping.tsv',sep='\t').set_index('feature_id').clock_feature_name
def names(f,key):
 v=read_elem(f[key]);ids=pd.Series(v.index.astype(str),index=v.index)
 fallback=v.feature_name.astype(str) if 'feature_name' in v else ids
 mapped=ids.map(aliases);nm=mapped.fillna(fallback);amb=nm.duplicated(keep=False)&mapped.isna();nm.loc[amb]=ids.loc[amb]
 assert nm.is_unique
 return pd.Index(nm)
coverage=[]
for co in ['HVS','Hodge','HBCC']:
 sub=md[md.cohort==co];loc=pd.Series(sub.index.values,index=sub.author_cell_id)
 if co=='Hodge':
  cli=pd.read_csv(P/'singlecell_mixedlm_20261115/tables/Hodge_cells.csv.gz');sel=cli[cli.cell_type.isin(['Astrocytes','Excitatory_Neurons'])]
  key='cell_id' if 'cell_id' in sel else 'sample_name';ids=sel[key].astype(str)
  gi=pd.read_csv(P/'age_gap_cohorts/Hodge/human_MTG_2018-06-14_genes-rows.csv');gn=pd.Index(gi['gene'].astype(str))
  source={g:(g if g in gn else ('CTGF' if g=='CCN2' and 'CTGF' in gn else None)) for g in requested}
  use=[g for g in extra if source[g] is not None]
  if use:
   x=sp.load_npz(P/'tf_clock_20261117/data/Hodge_counts.npz');keep=ids.isin(loc.index).values
   row=loc.loc[ids[keep]].values;raw[np.ix_(row,requested.get_indexer(use))]=x[keep][:,gn.get_indexer([source[g] for g in use])].toarray()
  for g in requested:coverage.append({'cohort':co,'source_file':'Hodge_counts.npz','gene':g,'source_feature':source[g],'assayed':source[g] is not None,'n_selected_cells':len(sub)})
 else:
  specs=[(P/f'age_gap_cohorts/HVS/{s}.h5ad','raw/X','raw/var') for s in ['L23IT','L4IT','L5IT','L5ET','L6IT','L6ITCar3','L6CT','L56NP','L6b']] if co=='HVS' else [(P/'inhibitory_external/HBCC.h5ad','X','var')]
  for path,xkey,vkey in specs:
   with h5py.File(path) as f:
    obs=read_elem(f['obs']);gn=names(f,vkey);keep=np.asarray(obs.index.isin(loc.index));nkeep=int(keep.sum())
    source={g:(g if g in gn else ('CTGF' if g=='CCN2' and 'CTGF' in gn else None)) for g in requested}
    use=[g for g in extra if source[g] is not None]
    for g in requested:coverage.append({'cohort':co,'source_file':path.name,'gene':g,'source_feature':source[g],'assayed':source[g] is not None,'n_selected_cells':nkeep})
    if not use:continue
    gene_pos=gn.get_indexer([source[g] for g in use]);out_pos=requested.get_indexer(use);a=f[xkey];ptr=a['indptr'][:]
    for lo in range(0,len(obs),8192):
     hi=min(lo+8192,len(obs));ii=np.flatnonzero(keep[lo:hi])
     if not len(ii):continue
     l,r=ptr[lo],ptr[hi];x=sp.csr_matrix((a['data'][l:r],a['indices'][l:r],ptr[lo:hi+1]-l),shape=(hi-lo,len(gn)))
     dest=loc.loc[obs.index[lo:hi][ii]].values;raw[np.ix_(dest,out_pos)]=x[ii][:,gene_pos].toarray()
    print('RECOVERED',co,path.name,nkeep,use,flush=True)
raw.flush()
norm=np.lib.format.open_memmap(O/'data/review_marker_log1p_CP10K.npy',mode='w+',dtype='float32',shape=raw.shape)
norm[:]=np.log1p(raw*1e4/md.shared_count_total.values[:,None]);norm.flush()
pd.DataFrame({'gene':requested}).to_csv(O/'data/review_marker_genes.tsv',sep='\t',index=False)
pd.DataFrame(coverage).to_csv(O/'results/source_marker_measurability.tsv',sep='\t',index=False)
evidence=[]
for (co,c),d in md.groupby(['cohort','cluster_id']):
 x=raw[d.index];z=norm[d.index];assayed=np.isfinite(x);na=assayed.sum(0)
 with np.errstate(invalid='ignore',divide='ignore'):
  mean=np.nansum(z,axis=0)/na;pct=np.nansum(x>0,axis=0)*100/na
 evidence.append(pd.DataFrame({'cohort':co,'cluster_id':c,'gene':requested,'n_cells':len(d),'n_assayed':na,'mean_log1p_CP10K':mean,'pct_expressed':pct}))
pd.concat(evidence).to_csv(O/'results/recovered_cohort_cluster_marker_evidence.tsv',sep='\t',index=False)
(O/'provenance/marker_recovery_audit.json').write_text(json.dumps({'canonical_gene_count':len(requested),'markers_requested_outside_common_matrix':extra.tolist(),'canonical_alias':{'CCN2':'CTGF in Hodge; ENSG00000118523'},'not_assayed_encoded_as':'NaN, not zero','same_cells':True,'normalization_denominator':'frozen shared-feature raw library size'},indent=2),encoding='utf-8')
print('MARKER_RECOVERY_COMPLETE',flush=True)
