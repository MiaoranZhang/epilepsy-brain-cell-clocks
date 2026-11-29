"""Summarize expression, detection and MAST statistics in discovery-cohort nuclei."""
import os
from pathlib import Path
from hashlib import sha256
import gzip
import pandas as pd
import numpy as np
from scipy.io import mmread

out=Path(os.environ['CLOCK_DATA_ROOT'])/'full_nuclei_fig123_20261123'/'expression_summary'
out.mkdir(exist_ok=True,parents=True)
root=Path(os.environ['CLOCK_DATA_ROOT'])
tag='GSE190452_Excitatory_Neurons'
src=root/'tf_clock_20261117'/'data'/tag
meta=pd.read_csv(src/'cells.tsv',sep='\t')
genes=pd.Index(pd.read_csv(src/'genes.tsv',sep='\t').gene)
with gzip.open(src/'expression.mtx.gz','rb') as handle:
    x=mmread(handle).tocsr()
assert x.shape==(len(genes),len(meta)) and genes.is_unique and meta.cell_id.is_unique
assert meta.groupby('case').size().to_dict()=={0:13997,1:6618} and meta.groupby('case').donor.nunique().eq(4).all()
ident=sha256(('\n'.join(sorted(meta.cell_id))+'\n').encode()).hexdigest()
mast=pd.read_csv(out.parent/'results'/('MAST_'+tag+'.tsv'),sep='\t').query("family=='TF'").set_index('gene')
rows=[]
for gene in ['JUNB','JUND','FOSB','FOS']:
    v=x[genes.get_loc(gene)].toarray().ravel()
    assert np.isfinite(v).all() and (v>=0).all()
    for case,g in meta.groupby('case'):
        a=v[g.index];pos=np.sort(a[a>0])
        if gene in ['FOSB','FOS']:
            assert len(pos)=={'FOSB':[793,185],'FOS':[1236,375]}[gene][case]
        m=mast.loc[gene]
        assert m.n_cells==len(meta) and m.n_donors==meta.donor.nunique()
        rows.append(dict(gene=gene,case=case,group=['Control','Epilepsy'][case],donors=g.donor.nunique(),nuclei=len(a),
            detected=len(pos),percent=len(pos)*100/len(a),positive_median=np.median(pos),all_nuclei_mean=np.mean(a),
            MAST_H_all_nuclei_P=m.p,MAST_TF_family_q=m.q_family,MAST_default_coef=m.coef,nuclear_ID_sha256=ident))
pd.DataFrame(rows).to_csv(out/'summary.tsv',sep='\t',index=False)
