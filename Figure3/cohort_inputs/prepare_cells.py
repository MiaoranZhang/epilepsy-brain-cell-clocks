"""Recover every author-annotated Exc nucleus used in the frozen pseudobulk.
Stream raw shared counts; verify donor sums against the existing analysis.
No additional cell/gene count or prevalence threshold is applied.
"""
from pathlib import Path
import os
import json, time
import numpy as np, pandas as pd, h5py
from scipy import sparse as sp
from anndata.io import read_elem

P=Path(os.environ["CLOCK_DATA_ROOT"]).expanduser().resolve()
BASE=P/'pooled_JUND_author_Exc_20261117'
O=BASE/'loo_umap_20261117'
for folder in ['data','provenance']:
    (O/folder).mkdir(parents=True,exist_ok=True)
md=pd.read_csv(BASE/'provenance/all_aggregate_donors.tsv',sep='\t').set_index('sample')
pb={co:pd.read_csv(BASE/f'data/{co}_counts.tsv.gz',sep='\t',index_col=0) for co in ['HVS','Hodge','HBCC']}
genes=pd.Index(sorted(set.intersection(*(set(x.index) for x in pb.values()))))
assert len(genes)==16916
aliases=pd.read_csv(P/'metadata/GSE190452_clock_gene_name_mapping.tsv',sep='\t').set_index('feature_id').clock_feature_name

def names(f,key):
    v=read_elem(f[key]); ids=pd.Series(v.index.astype(str),index=v.index)
    fallback=v.feature_name.astype(str) if 'feature_name' in v else ids
    mapped=ids.map(aliases); nm=mapped.fillna(fallback)
    ambiguous=nm.duplicated(keep=False)&mapped.isna();nm.loc[ambiguous]=ids.loc[ambiguous]
    assert nm.is_unique
    return pd.Index(nm)

handles={k:open(O/f'data/shared_counts_{k}.bin','wb') for k in ['x','i','p']}
np.array([0],dtype='<i4').tofile(handles['p'])
nnz=0; cell_parts=[]; audit=[]; total_cells=0

def push(x,cells,co):
    global nnz,total_cells
    x=sp.csr_matrix(x,dtype=np.float32);x.sort_indices()
    assert np.isfinite(x.data).all() and (x.data>=0).all() and np.array_equal(x.data,np.rint(x.data))
    assert nnz+x.nnz<np.iinfo(np.int32).max
    x.data.astype('<f4').tofile(handles['x']);x.indices.astype('<i4').tofile(handles['i'])
    (x.indptr[1:].astype(np.int64)+nnz).astype('<i4').tofile(handles['p']);nnz+=x.nnz
    cells=cells.copy();cells['cell_id']=co+'__'+cells['author_cell_id'].astype(str)
    cells['sample']=co+'__'+cells['donor'].astype(str)
    clinical=md.loc[cells['sample'],['age','sex','case','region','cohort','indication','schizophrenia','sampling']].reset_index(drop=True)
    for k in clinical:cells[k]=clinical[k].values
    cells['group']=np.where(cells['case']==1,'Epilepsy','Reference')
    cells['shared_count_total']=np.asarray(x.sum(axis=1)).ravel()
    assert (cells['shared_count_total']>0).all(), 'Zero-library cells require explicit review, not automatic deletion'
    cells['JUND_log1p_CP10K']=np.log1p(x[:,genes.get_loc('JUND')].toarray().ravel()/cells['shared_count_total'].values*1e4)
    cell_parts.append(cells);total_cells+=len(cells)
    return x

for co in ['HVS','Hodge','HBCC']:
    donors=pd.Index(md.loc[md.cohort==co,'donor']);sums=np.zeros((len(donors),len(genes)),dtype=np.int64)
    n_donor=np.zeros(len(donors),dtype=np.int64)
    if co=='Hodge':
        cli=pd.read_csv(P/'singlecell_mixedlm_20261115/tables/Hodge_cells.csv.gz')
        selected=cli[cli.cell_type.isin(['Astrocytes','Excitatory_Neurons'])].copy()
        x=sp.load_npz(P/'tf_clock_20261117/data/Hodge_counts.npz')
        assert len(selected)==x.shape[0]
        anno=pd.read_csv(P/'age_gap_cohorts/Hodge/human_MTG_2018-06-14_samples-columns.csv')
        aa=anno[anno['class']=='Glutamatergic'].set_index('sample_name')
        idcol='cell_id' if 'cell_id' in selected else 'sample_name'
        keep=selected[idcol].isin(aa.index).values
        assert sum(keep)==10525
        kept=selected.loc[keep].copy();ids=kept[idcol].values
        geneinfo=pd.read_csv(P/'age_gap_cohorts/Hodge/human_MTG_2018-06-14_genes-rows.csv')
        gene_col=next(c for c in ['gene','gene_symbol','gene_name'] if c in geneinfo)
        gn=pd.Index(geneinfo[gene_col].astype(str));pos=gn.get_indexer(genes);assert (pos>=0).all()
        cells=pd.DataFrame({'author_cell_id':ids,'donor':aa.loc[ids,'donor'].values,
                            'author_class':'Glutamatergic','author_subclass':'Not provided as a separate field',
                            'author_fine_type':aa.loc[ids,'cluster'].astype(str).values})
        x=push(x[keep][:,pos],cells,co)
        ix=donors.get_indexer(cells.donor);assert (ix>=0).all()
        A=sp.csr_matrix((np.ones(len(ix),dtype=np.int64),(ix,np.arange(len(ix)))),shape=(len(donors),len(ix)))
        sums+=(A@x.astype(np.int64)).toarray();n_donor+=np.bincount(ix,minlength=len(donors))
    else:
        specs=[(P/f'age_gap_cohorts/HVS/{s}.h5ad','raw/X','raw/var','Class','Subclass','Supertype','Neuronal: Glutamatergic')
               for s in ['L23IT','L4IT','L5IT','L5ET','L6IT','L6ITCar3','L6CT','L56NP','L6b']] if co=='HVS' else [
               (P/'inhibitory_external/HBCC.h5ad','X','var','class','subclass','subtype','EN')]
        for path,xkey,vkey,cl,sub,fine,label in specs:
            with h5py.File(path) as f:
                obs=read_elem(f['obs']);gn=names(f,vkey);pos=gn.get_indexer(genes);assert (pos>=0).all()
                keep=obs[cl].astype(str).eq(label).values & obs.donor_id.astype(str).isin(donors).values
                g=f[xkey];assert g.attrs['encoding-type']=='csr_matrix';ptr=g['indptr'][:]
                subtotal=0
                for lo in range(0,len(obs),8192):
                    hi=min(lo+8192,len(obs));ii=np.flatnonzero(keep[lo:hi])
                    if len(ii)==0:continue
                    a,b=ptr[lo],ptr[hi]
                    x=sp.csr_matrix((g['data'][a:b],g['indices'][a:b],ptr[lo:hi+1]-a),shape=(hi-lo,len(gn)))[ii][:,pos]
                    z=obs.iloc[lo:hi].iloc[ii]
                    cells=pd.DataFrame({'author_cell_id':z.index.astype(str),'donor':z.donor_id.astype(str).values,
                                        'author_class':z[cl].astype(str).values,'author_subclass':z[sub].astype(str).values,
                                        'author_fine_type':z[fine].astype(str).values if fine in z else ''})
                    x=push(x,cells,co);ix=donors.get_indexer(cells.donor);assert (ix>=0).all()
                    A=sp.csr_matrix((np.ones(len(ix),dtype=np.int64),(ix,np.arange(len(ix)))),shape=(len(donors),len(ix)))
                    sums+=(A@x.astype(np.int64)).toarray();n_donor+=np.bincount(ix,minlength=len(donors));subtotal+=len(ii)
                print('CELL_INPUT',co,path.stem,subtotal,'cumulative',total_cells,'nnz',nnz,flush=True)
    expected=pb[co].loc[genes,donors].T.to_numpy(dtype=np.int64)
    assert np.array_equal(sums,expected),f'Raw pseudobulk mismatch {co}: {np.abs(sums-expected).max()}'
    assert np.array_equal(n_donor,md.loc[co+'__'+donors,'n_nuclei'].values)
    audit.append({'cohort':co,'n_donors':len(donors),'n_cells':int(n_donor.sum()),'all_16916_gene_donor_sums_match':True,'all_donor_cell_counts_match':True})
    print('RAW_SUM_AUDIT_PASSED',co,flush=True)

for h in handles.values():h.close()
cells=pd.concat(cell_parts,ignore_index=True)
assert len(cells)==337006 and cells.cell_id.is_unique
cells.to_csv(O/'data/cells.tsv.gz',sep='\t',index=False)
pd.DataFrame({'gene':genes}).to_csv(O/'data/shared_genes.tsv',sep='\t',index=False)
cells.groupby(['cohort','author_subclass','author_fine_type'],observed=True).size().rename('n_cells').reset_index().to_csv(O/'provenance/author_annotation_counts.tsv',sep='\t',index=False)
(O/'provenance/cell_input_audit.json').write_text(json.dumps({'n_cells':len(cells),'n_genes':len(genes),'nnz':nnz,'cohorts':audit,'no_new_cell_filters':True,'no_new_expression_prevalence_filters':True,'binary_layout':'CSC genes by cells; x float32, i and p int32 little endian','created_unix_time':time.time()},indent=2))
print('CELL_PREP_COMPLETE',len(cells),len(genes),nnz,flush=True)
