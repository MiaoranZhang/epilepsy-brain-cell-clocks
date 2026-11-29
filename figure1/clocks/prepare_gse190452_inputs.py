import os
from pathlib import Path
import numpy as np,pandas as pd,scipy.sparse as sp,scipy.io as sio,gzip,json,gc
R=Path(os.environ['CLOCK_DATA_ROOT'])
B=Path(os.environ['EPILEPSY_CSF_ROOT'])
for folder in ['metadata', 'data']:
    (R/folder).mkdir(parents=True,exist_ok=True)
P=B/'results/pilot/GSE190452/donor_pseudobulk_module_localization_v1'
meta=pd.read_csv(P/'annotated_cell_metadata.tsv.gz',sep='\t',index_col=0)
review=pd.read_csv(P/'cluster_annotation_review.tsv',sep='\t')
print(review.loc[review.final_label.eq('Myeloid'),['cluster','auto_label','score_Microglia','score_Macrophage','top_markers']].to_string(index=False),flush=True)
meta.to_csv(R/'metadata/GSE190452_reused_cell_annotations.tsv.gz',sep='\t')
pm=pd.read_csv(P/'pseudobulk_sample_metadata.tsv',sep='\t')
pm.drop_duplicates('donor_id').to_csv(R/'metadata/GSE190452_donors_UNVERIFIED_clinical_crosswalk.tsv',sep='\t',index=False)
ctmap={'Astrocyte':'Astrocytes','Oligodendrocyte':'Oligodendrocytes','OPC':'OPCs','Excitatory_neuron':'Excitatory_Neurons','Inhibitory_neuron':'Inhibitory_Neurons'}
mean_rows=[];cluster_rows=[];ann=[];marker_rows=[]
for donor,md in meta.groupby('donor_id',sort=True):
    mfile=next((B/'analysis_ready/GSE190452/10x').glob(donor+'*matrix.mtx.gz'))
    pre=str(mfile).replace('matrix.mtx.gz','')
    ft=pd.read_csv(pre+'features.tsv.gz',sep='\t',header=None)
    genes=ft[1].astype(str).to_numpy()
    bc=pd.read_csv(pre+'barcodes.tsv.gz',sep='\t',header=None)[0].map(lambda x:donor+'__'+x)
    ix=pd.Index(bc).get_indexer(md.index);assert (ix>=0).all()
    with gzip.open(mfile,'rb') as f:X=sio.mmread(f).T.tocsr()[ix].astype(np.float32)
    # Preserve distinct Ensembl features and reproduce Seurat make.unique naming used in the released reference.
    mapping=pd.read_csv(R/'metadata/GSE190452_clock_gene_name_mapping.tsv',sep='\t')
    assert list(ft[0])==list(mapping.feature_id) and list(genes)==list(mapping.original_symbol)
    ug=pd.Index(mapping.clock_feature_name)
    assert ug.is_unique and len(ug)==X.shape[1]
    totals=np.asarray(X.sum(1)).ravel()
    X=sp.diags(1e4/totals)@X;X=X.tocsr();X.data=np.log1p(X.data)
    md=md.copy();md['clock_cell_type']=md.cell_type.map(ctmap).fillna('Not_applicable')
    # Do not silently equate mixed Myeloid with Microglia. Keep a separately labelled exploratory proxy.
    md.loc[md.cell_type.eq('Myeloid'),'clock_cell_type']='Myeloid_microglia_proxy'
    for ct,inds in md.groupby('clock_cell_type').indices.items():
        if ct=='Not_applicable':continue
        v=np.asarray(X[inds].mean(0)).ravel()
        mean_rows.append(pd.Series(v,index=ug,name=donor+'__'+ct))
        ann.append({'sample':donor+'__'+ct,'donor':donor,'cell_type':ct,'n_cells':len(inds),'condition':md.iloc[0].condition,'wave':md.iloc[0].accession_wave_proxy})
    for cl,inds in md.groupby('leiden').indices.items():
        v=np.asarray(X[inds].mean(0)).ravel()
        cluster_rows.append(pd.Series(v,index=ug,name=donor+'__cluster'+str(cl)))
    # Save normalized sparse input for age distributions after clock files are downloaded.
    sp.save_npz(R/'data'/f'{donor}_lognorm.npz',X)
    md.to_csv(R/'data'/f'{donor}_cells.tsv.gz',sep='\t')
    pd.Series(ug).to_csv(R/'data'/f'{donor}_genes.tsv',index=False,header=False)
    print('PREPARED',donor,X.shape,flush=True)
    del X;gc.collect()
pd.DataFrame(mean_rows).to_csv(R/'data/GSE190452_mean_cell_lognorm.tsv.gz',sep='\t')
pd.DataFrame(cluster_rows).to_csv(R/'data/GSE190452_cluster_mean_lognorm.tsv.gz',sep='\t')
pd.DataFrame(ann).to_csv(R/'metadata/GSE190452_clock_groups.tsv',sep='\t',index=False)
print('COMPLETE',flush=True)
