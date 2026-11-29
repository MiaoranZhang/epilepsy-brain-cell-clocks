"""Extract controls exactly as included in Figure 1. Run."""
from pathlib import Path
import csv
import gzip
import zipfile
import os
import numpy as np
import pandas as pd
from scipy import sparse as sp, io as sio
from scipy.stats import pearsonr
from itertools import permutations
from statsmodels.stats.multitest import multipletests

P=Path(os.environ['CLOCK_DATA_ROOT'])
BASE=P/'brain_clock_benchmark_20261121'
RAW=Path(os.environ['EPILEPSY_CSF_ROOT'])/'analysis_ready/GSE190452/10x'
AGE=P/'singlecell_mixedlm_20261115/tables'
CLASSES=['Astrocytes','Excitatory_Neurons','Inhibitory_Neurons','Microglia','Oligodendrocytes','OPCs']

def metadata(cohort):
    frame=pd.read_csv(AGE/f'{cohort}_cells.csv.gz')
    data=frame.loc[frame.case.eq(0),['cell_id','donor','age','sex','cell_type','clock_age']].copy()
    assert data.donor.nunique()==4 and data.cell_id.is_unique
    assert set(data.cell_type)==set(CLASSES)
    return data.reset_index(drop=True)

def prepare_gse(md):
    anno=pd.read_csv(P/'metadata/GSE190452_clock_gene_name_mapping.tsv',sep='\t')
    features=pd.DataFrame({'gene':anno.clock_feature_name,'ensembl_id':anno.feature_id,'original_symbol':anno.original_symbol})
    arrays=[]; rows=[]
    for key,group in md.groupby('donor',sort=False):
        loc=next(RAW.glob(key+'*matrix.mtx.gz'))
        prefix=str(loc).removesuffix('matrix.mtx.gz')
        genes=pd.read_csv(prefix+'features.tsv.gz',sep='\t',header=None)
        assert genes[0].equals(anno.feature_id) and genes[1].equals(anno.original_symbol)
        barcodes=pd.Index(key+'__'+pd.read_csv(prefix+'barcodes.tsv.gz',header=None)[0])
        ix=barcodes.get_indexer(group.cell_id)
        assert min(ix)>=0
        with gzip.open(loc,'rb') as f: mat=sio.mmread(f).T.tocsr()[ix].astype('int32')
        arrays.append(mat);rows.extend(group.index)
    return sp.vstack(arrays).tocsr()[np.argsort(rows)],features

def prepare_hodge(md):
    directory=P/'age_gap_cohorts/Hodge'
    features=pd.read_csv(directory/'human_MTG_2018-06-14_genes-rows.csv')
    keep=~features.gene.str.upper().str.startswith('ERCC-')
    all_mats=[]
    with zipfile.ZipFile(directory/'verified_counts.zip') as z:
        members=[n for n in z.namelist() if n.endswith('-matrix.csv')]
        assert len(members)==2
        for member in members:
            blocks=[]; buf=[]
            with z.open(member) as f:
                names=next(csv.reader([f.readline().decode('utf-8-sig')]))[1:]
                idx=pd.Index(names).get_indexer(md.cell_id)
                assert min(idx)>=0
                for i,line in enumerate(f):
                    identity,values=line.split(b',',1)
                    assert int(identity.strip(b'"'))==features.entrez_id.iat[i]
                    if keep.iat[i]:
                        row=np.fromstring(values,sep=',',dtype=np.int32)
                        assert len(row)==len(names)
                        buf.append(row[idx])
                        if len(buf)==256:
                            blocks.append(sp.csr_matrix(np.stack(buf)));buf=[]
                assert i+1==len(features)
                if buf: blocks.append(sp.csr_matrix(np.stack(buf)))
            all_mats.append(sp.vstack(blocks).T.tocsr())
            print('finished',member,flush=True)
    return (all_mats[0]+all_mats[1]).tocsr(),features.loc[keep,['gene','entrez_id']].reset_index(drop=True)

def baseline():
    rows=[]; donor_tables=[]
    for co in ['GSE190452','Hodge']:
        md=metadata(co)
        agg=md.groupby(['cell_type','donor','age'],as_index=False).agg(predicted_age=('clock_age','mean'),n_nuclei=('cell_id','size'))
        agg.insert(0,'cohort',co); donor_tables.append(agg)
        for ct,part in agg.groupby('cell_type'):
            cells=md.loc[md.cell_type.eq(ct)]
            r,p=pearsonr(part.age,part.predicted_age)
            rc,pc=pearsonr(cells.age,cells.clock_age)
            perms=np.array([abs(pearsonr(i,part.predicted_age)[0]) for i in permutations(part.age)])
            rows.append(dict(cohort=co,cell_type=ct,n_donors=len(part),n_nuclei=len(cells),donor_r=r,donor_p_two_sided=p,donor_exact_permutation_p=np.mean(perms>=abs(r)-1e-12),nucleus_r=rc,nucleus_naive_p=pc))
    out=pd.DataFrame(rows)
    out['donor_q_BH_within_cohort_six']=out.groupby('cohort').donor_p_two_sided.transform(lambda x:multipletests(x,method='fdr_bh')[1])
    out.to_csv(BASE/'results/baseline_control_correlations.tsv',sep='\t',index=False)
    pd.concat(donor_tables).to_csv(BASE/'results/baseline_control_donors.tsv',sep='\t',index=False)

if __name__=='__main__':
    baseline()
    for cohort,prep in [('GSE190452',prepare_gse),('Hodge',prepare_hodge)]:
        out=BASE/'inputs'/cohort
        out.mkdir(exist_ok=True)
        if (out/'READY').exists():continue
        meta=metadata(cohort);mat,genes=prep(meta)
        assert mat.shape==(len(meta),len(genes)) and genes.gene.is_unique
        assert mat.min()>=0 and np.asarray(mat.sum(1)).min()>0
        sp.save_npz(out/'counts.npz',mat)
        genes.to_csv(out/'genes.tsv',sep='\t',index=False)
        meta.to_csv(out/'cells.tsv.gz',sep='\t',index=False)
        (out/'READY').write_text(str(mat.shape)+'\n')
        print(cohort,mat.shape,'READY',flush=True)
