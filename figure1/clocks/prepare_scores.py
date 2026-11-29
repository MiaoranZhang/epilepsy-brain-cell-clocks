"""Recover per-cell five-fold averaged predictions, without new QC cutoffs.
Run with the original dataset layout; preserves previous eligible donors, annotations and clock scoring.
"""
import os
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:
    os.environ[k]='1'
from pathlib import Path
import sys,json,csv,zipfile
import numpy as np
import pandas as pd
P=Path(os.environ['CLOCK_DATA_ROOT']); O=P/'singlecell_mixedlm_20261115'
T=O/'tables'; T.mkdir(exist_ok=True,parents=True)
from clock_weights import clock, manifest
from hodge_metadata import get_hodge_clinical
F=[f'fold_{i}' for i in range(1,6)]
AUDIT=[]

def verify(d,old,keys,old_score='clock_age',tag=''):
    g=d.groupby(keys,observed=True).clock_age.agg(['mean','size']).reset_index()
    j=g.merge(old[keys+[old_score,'n_nuclei']],on=keys,validate='one_to_one')
    assert len(j)==len(g)==len(old),(tag,len(j),len(g),len(old))
    assert (j['size']==j.n_nuclei).all(),tag
    err=float(np.max(np.abs(j['mean']-j[old_score])))
    np.testing.assert_allclose(j['mean'],j[old_score],rtol=1e-10,atol=1e-8)
    AUDIT.append(dict(dataset=tag,n_groups=len(j),max_abs_prediction_error=err))

def save(d,name):
    assert d[['cell_id','donor','cell_type','clock_age','age','sex','case']].notna().all().all()
    assert not d.duplicated(['cell_id']).any(),name
    assert d.groupby('donor')[['age','sex','case']].nunique().le(1).all().all()
    d.to_csv(T/f'{name}_cells.csv.gz',index=False)
    print(name,'SAVED',len(d),'cells',d.donor.nunique(),'donors',flush=True)

def hodge():
    dest=T/'Hodge_cells.csv.gz'
    if dest.exists():return
    p=P/'age_gap_cohorts/Hodge'
    meta=pd.read_csv(p/'human_MTG_2018-06-14_samples-columns.csv',index_col='sample_name')
    ann=pd.read_csv(p/'human_MTG_2018-06-14_genes-rows.csv',dtype={'entrez_id':str})
    genes=pd.Index(ann.gene.astype(str));assert genes.is_unique
    ct=meta['class'].map({'Glutamatergic':'Excitatory_Neurons','GABAergic':'Inhibitory_Neurons'})
    ct=ct.fillna(meta.cluster.str.split().str[0].map({'Astro':'Astrocytes','Micro':'Microglia','Oligo':'Oligodendrocytes','OPC':'OPCs'}))
    pars={c:clock(c,genes) for c in manifest.index}
    sel=np.unique(np.concatenate([v[0] for v in pars.values()])); coords=dict(zip(sel,range(len(sel))))
    mat=np.zeros((len(sel),len(meta)),dtype=np.int32); total=np.zeros(len(meta),dtype=np.int64)
    with zipfile.ZipFile(p/'verified_counts.zip') as z:
        for member in [n for n in z.namelist() if n.endswith('-matrix.csv')]:
            print('Hodge reading',member,flush=True)
            with z.open(member) as f:
                names=next(csv.reader([f.readline().decode('utf-8-sig')]))[1:]
                order=pd.Index(names).get_indexer(meta.index);assert (order>=0).all()
                for i,row in enumerate(f):
                    gid,vals=row.split(b',',1);assert gid.decode().strip('"')==ann.entrez_id.iloc[i]
                    x=np.fromstring(vals,sep=',',dtype=np.int64)[order];assert (x>=0).all()
                    if not genes[i].upper().startswith('ERCC-'):total+=x
                    if i in coords:mat[coords[i]]+=x.astype(np.int32)
                assert i+1==len(genes)
    out=[]
    for c,(pos,beta,offset,_,_) in pars.items():
        ix=np.flatnonzero(ct.eq(c)); x=mat[np.searchsorted(sel,pos)][:,ix].T
        pred=np.log1p(x*(1e4/total[ix])[:,None])@beta+offset
        d=pd.DataFrame(pred,columns=F)
        d['clock_age']=d[F].mean(axis=1);d['cell_id']=meta.index[ix];d['donor']=meta.donor.iloc[ix].to_numpy()
        d['cell_type']=c;d['fine_type']=meta.cluster.iloc[ix].to_numpy()
        d['subclass']=d.fine_type.str.split().str[2] if c=='Inhibitory_Neurons' else 'not_inhibitory'
        out.append(d)
    d=pd.concat(out,ignore_index=True)
    cl=get_hodge_clinical().rename(columns={'Hemisphere Sampled':'hemisphere'})
    d=d.merge(cl[['donor','age','sex','case','hemisphere','indication']],on='donor',validate='many_to_one')
    d['region']='MTG'
    old=pd.read_csv(P/'age_gap_cohorts/Hodge_donor_predictions.tsv',sep='\t')
    verify(d,old,['donor','cell_type'],tag='Hodge')
    save(d,'Hodge')

def gse():
    if (T/'GSE190452_cells.csv.gz').exists():return
    d=pd.read_csv(P/'results/GSE190452_sc_clock_cell_predictions.tsv.gz',sep='\t').rename(columns={'predicted_age':'clock_age'})
    # The secondary cluster-9 subset overlaps the primary myeloid proxy; retain only the original six class definitions here.
    d=d[~d.cell_type.eq('Microglia_like_cluster9')].copy()
    d['cell_type']=d.cell_type.replace({'Myeloid_microglia_proxy':'Microglia'})
    cl=pd.read_csv(P/'GSE190452_user_confirmed_20261115/GSE190452_clinical_USER_CONFIRMED.tsv',sep='\t').rename(columns={'donor_id':'donor'})
    d=d.merge(cl[['donor','age','sex','case','GSM_to_patient_mapping_verified_by_primary_source']],on='donor',validate='many_to_one')
    md=pd.read_csv(P/'metadata/GSE190452_reused_cell_annotations.tsv.gz',sep='\t')
    d=d.merge(md[['cell_id','accession_wave_proxy']],on='cell_id',validate='one_to_one');d['region']='neocortex'
    ann=pd.read_csv(P/'VIP_skill_validation_20261115/tables/cell_annotation_with_clock.csv.gz',usecols=['cell_id','primary_test_class','reference_expanded_test_class','cluster_id','clock_age'])
    d=d.merge(ann.rename(columns={'clock_age':'previous_annotation_clock'}),on='cell_id',how='left',validate='one_to_one')
    valid=d.previous_annotation_clock.notna();np.testing.assert_allclose(d.loc[valid,'clock_age'],d.loc[valid,'previous_annotation_clock'])
    d['subclass']=d.primary_test_class.fillna('not_inhibitory');d['fine_type']=d.cluster_id.astype('Int64').astype(str)
    save(d,'GSE190452')

if __name__=='__main__':
    jobs={'Hodge':hodge,'GSE190452':gse}
    for name in sys.argv[1:] or jobs:jobs[name]()
    (T/('prediction_recovery_audit_'+('_'.join(sys.argv[1:]) or 'all')+'.json')).write_text(json.dumps(AUDIT,indent=2))
