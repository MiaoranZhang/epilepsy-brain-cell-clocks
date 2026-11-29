"""Build a donor-level comparison from frozen predictions; do not refit on controls."""
import os
from pathlib import Path
from itertools import permutations
import numpy as np
import pandas as pd
from scipy.stats import pearsonr

DATA=(Path(os.environ['CLOCK_DATA_ROOT']) / 'brain_clock_benchmark_20261121') / 'results'

def read_named(name):
    files=list(DATA.rglob(name))
    if len(files)!=1:raise ValueError((name,files))
    return pd.read_csv(files[0],sep='\t')


def bh(values):
    x=np.array(values);order=np.argsort(x);n=len(x)
    y=np.minimum.accumulate((x[order]*n/np.arange(1,n+1))[::-1])[::-1]
    return np.minimum(1,y)[np.argsort(order)]


def compare_models():
    files=[read_named(f'mural_{c}.tsv') for c in ['GSE190452','Hodge']]
    mur=pd.concat(files,ignore_index=True)
    assert mur.orig_sc_max_error.max()<1e-5 and mur[~mur.model.eq('sc')].orig_sc_max_error.isna().all()
    base=read_named('baseline_control_donors.tsv')
    join=['cohort','cell_type','donor','age','n_nuclei']
    native=mur[mur.model=='sc'].merge(base,on=join,validate='one_to_one')
    assert len(native)==47 and (native.prediction-native.predicted_age).abs().max()<1e-5
    sca=read_named('scAgeClock_donor_predictions.tsv')
    assert len(base.merge(sca,on=join,validate='one_to_one'))==len(sca)==len(base)
    donor=pd.concat([base.assign(model='sc'),mur[mur.model!='sc'].rename(columns={'prediction':'predicted_age'}),sca.assign(model='GMA')],ignore_index=True)[join+['model','predicted_age']]
    assert not donor.duplicated(['donor','cohort','cell_type','model']).any()
    stats=[]
    for (cohort,cell,model),g in donor.groupby(['cohort','cell_type','model']):
        x=g.age.to_numpy();y=g.predicted_age.to_numpy(dtype=float)
        r,p=pearsonr(x,y);v=np.array([abs(pearsonr(x,z).statistic) for z in permutations(y)])
        stats.append(dict(cohort=cohort,cell_type=cell,model=model,n_donors=len(x),n_nuclei=g.n_nuclei.sum(),
                          r=r,p_two_sided=p,exact_permutation_p=(v>=abs(r)-1e-12).mean(),
                          MAE_years=np.mean(np.abs(y-x)),mean_bias_years=np.mean(y-x)))
    d=pd.DataFrame(stats)
    assert len(d)==48 and pd.Series(d.p_two_sided).notna().all()
    d['q_6_types']=d.groupby(['cohort','model']).p_two_sided.transform(bh)
    d['q_24_all_models']=d.groupby('cohort').p_two_sided.transform(bh)
    d['interpretation']=np.where(d.model.eq('GMA')&d.cohort.eq('Hodge'),'Hodge 3/4 donor IDs in train_val (microglia 3/3)','')
    d.to_csv(DATA/'four_clock_donor_pearson.tsv',sep='\t',index=False)


if __name__ == "__main__":
    compare_models()
