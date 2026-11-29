"""Reuse frozen clocks and fits; recover atlas embedding without new QC or labels.
Python preparation preserves the existing Scanpy workflow; figures are drawn in R.
"""
import os
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMBA_NUM_THREADS']:
    os.environ[k]='8'
from pathlib import Path
import json, shutil, hashlib
import numpy as np
import pandas as pd
import scipy.sparse as sp
import scanpy as sc
import anndata as ad
P=Path(os.environ['CLOCK_DATA_ROOT'])
O=P/'Figure1_GSE190452_Hodge_20261115'
S=O/'source_data'; S.mkdir(parents=True,exist_ok=True)
T=P/'singlecell_mixedlm_20261115/tables'
cts=['Astrocytes','Excitatory_Neurons','Inhibitory_Neurons','Microglia','OPCs','Oligodendrocytes']
fits=pd.concat([pd.read_csv(T/f'{cohort}_mixedlm_results.csv') for cohort in ['GSE190452','Hodge']],ignore_index=True)
fits=fits.query("family == 'major_class' and model == 'age_sex' and estimator == 'REML'")
fits=fits[fits.cohort.isin(['GSE190452','Hodge'])].copy()
assert len(fits)==12 and (fits.family_size==6).all() and (fits.estimator=='REML').all()
fits.to_csv(S/'primary_mixedlm_results.csv',index=False)
focus= ['Astrocytes','Excitatory_Neurons']
donors=[];cells=[]
for cohort in ['GSE190452','Hodge']:
    d=pd.read_csv(T/f'{cohort}_cells.csv.gz')
    d['cohort']=cohort
    d['sex']=d.sex.replace({'M':'Male','F':'Female'})
    for ct,z in d.groupby('cell_type'):
        fit=fits[(fits.cohort==cohort)&(fits.label==ct)].iloc[0]
        assert len(z)==fit.n_cells
        d.loc[z.index,'age_residual']=z.clock_age-fit.calibration_intercept-fit.calibration_age_slope*z.age
    summary=d.groupby(['cohort','donor','case','sex','age','cell_type'],observed=True).agg(n_nuclei=('cell_id','size'),clock_mean=('clock_age','mean'),clock_sd=('clock_age','std'),residual_mean=('age_residual','mean')).reset_index()
    donors.append(summary)
    cells.append(d[['cohort','cell_id','donor','cell_type','clock_age','age','sex','case','age_residual']])
pd.concat(donors).to_csv(S/'donor_clock_summaries.csv',index=False)
cell=pd.concat(cells)
cell.to_csv(S/'all_clock_cells.csv.gz',index=False)
cell[cell.cell_type.isin(focus)].to_csv(S/'focus_clock_cells.csv.gz',index=False)
allfits=pd.concat([pd.read_csv(T/f'{cohort}_mixedlm_results.csv') for cohort in ['GSE190452','Hodge']],ignore_index=True)
allfits=allfits[allfits.family.eq('major_class')]
allfits=allfits[allfits.cohort.isin(['GSE190452','Hodge'])]
allfits.to_csv(S/'sensitivity_models.csv',index=False)

# Original project annotation and complete cell universe (65,207 nuclei).
pieces=[];obs=[];genes=None
for fp in sorted((P/'data').glob('GSM*_lognorm.npz')):
    donor=fp.name.split('_')[0]
    m=pd.read_csv(P/'data'/f'{donor}_cells.tsv.gz',sep='\t',index_col=0)
    g=pd.read_csv(P/'data'/f'{donor}_genes.tsv',header=None)[0]
    if genes is None: genes=g
    else: assert g.equals(genes)
    x=sp.load_npz(fp).tocsr()
    assert len(m)==x.shape[0]
    pieces.append(x);obs.append(m)
X=sp.vstack(pieces,format='csr');meta=pd.concat(obs)
assert meta.index.is_unique and len(meta)==65207
assert set(cell.loc[cell.cohort=='GSE190452','cell_id']).issubset(meta.index)
meta.to_csv(S/'atlas_all_nuclei_metadata.csv.gz',index_label='cell_id')
meta.groupby(['donor_id','condition','cell_type']).size().rename('n_nuclei').reset_index().to_csv(S/'atlas_donor_composition.csv',index=False)
var=pd.DataFrame(index=pd.Index(genes,name='gene'))
atlas=ad.AnnData(X=X,obs=meta,var=var)
atlas.uns['log1p']={'base':None}
seed=20260829
if not (S/'atlas_all_nuclei_UMAP.csv.gz').exists():
    print('RECOVER EMBEDDING',atlas.shape,flush=True)
    # Exact visualization settings from the existing annotation script.
    sc.pp.highly_variable_genes(atlas,n_top_genes=3000,flavor='seurat',batch_key='donor_id',subset=False)
    hvg=atlas[:,atlas.var.highly_variable].copy()
    sc.tl.pca(hvg,n_comps=50,random_state=seed)
    atlas.obsm['X_pca']=hvg.obsm['X_pca']
    sc.pp.neighbors(atlas,n_neighbors=20,n_pcs=40,random_state=seed)
    sc.tl.umap(atlas,random_state=seed,min_dist=0.3)
    coords=meta.copy(); coords['UMAP_1']=atlas.obsm['X_umap'][:,0];coords['UMAP_2']=atlas.obsm['X_umap'][:,1]
    coords.to_csv(S/'atlas_all_nuclei_UMAP.csv.gz',index_label='cell_id')
    print('UMAP COMPLETE',len(coords),flush=True)

# Display markers come from the existing annotation marker list; no label changes.
markers={'Excitatory_neuron':['SLC17A7','CAMK2A'], 'Inhibitory_neuron':['GAD1','GAD2'],
         'Astrocyte':['AQP4','SLC1A3'], 'Oligodendrocyte':['MBP','PLP1'],
         'OPC':['PDGFRA','VCAN'], 'Myeloid':['C1QA','P2RY12'],
         'Endothelial':['CLDN5','VWF']}
inventory=[{'marker_group':g,'gene':gene,'present':gene in genes.values} for g,gs in markers.items() for gene in gs]
pd.DataFrame(inventory).to_csv(S/'marker_inventory.csv',index=False)
rows=[]
for level in ['cell_type','leiden']:
    for label,inds in meta.groupby(level,observed=True).indices.items():
        for group,gs in markers.items():
            for gene in gs:
                if gene not in genes.values: continue
                idx=int(np.flatnonzero(genes.values==gene)[0]); v=X[inds,idx].toarray().ravel()
                rows.append(dict(view=level,label=str(label),marker_group=group,gene=gene,n_cells=len(inds),pct_expressed=100*float((v>0).mean()),avg_expression=float(np.expm1(v).mean())))
dot=pd.DataFrame(rows)
dot['log_avg']=np.log1p(dot.avg_expression)
dot['scaled_avg']=dot.groupby(['view','gene']).log_avg.transform(lambda v:(v-v.mean())/v.std(ddof=1)).clip(-2.5,2.5)
dot.to_csv(S/'marker_dotplots.csv',index=False)
