"""Decompose the two published Figure 1 excitatory-neuron disease coefficients.
Run: python decompose_clock.py CLOCK_PROJECT OUTPUT_DIR
The input is the full class, not the MAST-sampled nuclei. No gene-specific tests.
"""
import sys, gzip
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.io import mmread

root, out = map(Path,sys.argv[1:3])
out.mkdir(parents=True,exist_ok=True)
cell='Excitatory_Neurons'
params=pd.read_csv(root/'resources/brain_clock/Supplementary_Data_Revision_1/Supplementary Data 5/Supplementary_Data_5e.csv',index_col=0)
intercept=params.loc['intercept'].mean()
beta=params.drop(index='intercept').loc[lambda x:x.ne(0).any(axis=1)].mean(axis=1)
imputation=pd.read_csv(root/f'resources/brain_clock/repository/Application of aging clocks to external data/imputation_data/sc_{cell}.csv').iloc[0]
results=pd.DataFrame({'gene':beta.index,'mean_clock_weight':beta.values}).set_index('gene')
for co in ['GSE190452','Hodge']:
    source=root/'tf_clock_20261117/data'/f'{co}_{cell}'
    ids=pd.read_csv(source/'genes.tsv',sep='\t').gene
    meta=pd.read_csv(source/'cells.tsv',sep='\t')
    assert ids.is_unique and meta.cell_id.is_unique
    with gzip.open(source/'expression.mtx.gz','rb') as fin:matrix=mmread(fin).tocsr()
    assert matrix.shape==(len(ids),len(meta))
    present=beta.index.intersection(ids)
    miss=beta.index.difference(present)
    X=matrix[pd.Index(ids).get_indexer(present)]
    pred=np.asarray(beta.loc[present].values @ X).ravel()+intercept+imputation[miss]@beta[miss]
    base=root/'singlecell_mixedlm_20261115/tables'
    known=pd.read_csv(base/f'{co}_cells.csv.gz').query('cell_type==@cell').set_index('cell_id')
    assert set(known.index)==set(meta.cell_id)
    known=known.loc[meta.cell_id]
    err=np.max(np.abs(known.clock_age.to_numpy()-pred))
    assert err<5e-5,(co,err)
    fit=pd.read_csv(base/f'{co}_mixedlm_results.csv').query("family=='major_class' and model=='age_sex' and label==@cell").iloc[0]
    # For covariates fixed within donor the exact GLS weights are n/(sigma_e^2+n*sigma_u^2).
    data=known.groupby('donor',sort=True)
    d=data.first()
    weights=data.size()/(fit.residual_variance+data.size()*fit.donor_variance)
    design=np.column_stack([np.ones(len(d)),d.age,pd.get_dummies(d.sex,drop_first=True).iloc[:,0],d.case]).astype(float)
    projection=np.linalg.solve(design.T@(weights.to_numpy()[:,None]*design),design.T*weights.to_numpy())[-1]
    assert abs(projection.sum())<1e-9 and abs(projection@d.age)<1e-9
    cellweights=(projection/data.size()).reindex(known.donor).to_numpy()
    contributions=np.asarray(X@cellweights).ravel()*beta.loc[present].to_numpy()
    assert abs(contributions.sum()-fit.effect)<1e-5,(co,contributions.sum(),fit.effect)
    results[co+'_measured']=results.index.isin(present)
    results[co+'_years']=0.
    results.loc[present,co+'_years']=contributions
    print(co,len(meta),len(present),'max prediction error',err,'sum',contributions.sum(),'published effect',fit.effect)
results['smaller_years']=results[['GSE190452_years','Hodge_years']].min(axis=1)
results.sort_values('smaller_years',ascending=False).to_csv(out/'clock_case_contribution.tsv',sep='\t')
