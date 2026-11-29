"""Apply the 18 fixed, five-fold cortical clocks to control-only CSR matrices."""
import os
from pathlib import Path
from hashlib import sha256
import numpy as np
import pandas as pd
from scipy import sparse
import sys

BASE = Path(os.environ['CLOCK_DATA_ROOT'])
OUT = BASE / 'brain_clock_benchmark_20261121'
MF = pd.read_csv(BASE/'audit/clock_model_manifest.tsv', sep='\t')
IMP = BASE / 'resources/brain_clock/repository/Application of aging clocks to external data/imputation_data'
SIZES = dict(Oligodendrocytes=200, Astrocytes=50, Microglia=50, OPCs=50,
             Excitatory_Neurons=100, Inhibitory_Neurons=100)


def run(cohort):
    folder = OUT/'inputs'/cohort
    genes = pd.Index(pd.read_csv(folder/'genes.tsv',sep='\t',keep_default_na=False).gene)
    obs = pd.read_csv(folder/'cells.tsv.gz',sep='\t')
    counts = sparse.load_npz(folder/'counts.npz')
    assert counts.shape==(len(obs),len(genes)) and obs.cell_id.is_unique
    library = np.asarray(counts.sum(1)).ravel()
    assert np.all(library>0) and obs.groupby('donor').age.nunique().eq(1).all()
    rows=[]
    for ct,indices in obs.groupby('cell_type').indices.items():
        d=obs.iloc[indices].reset_index(drop=True)
        x=counts[indices].astype(float).multiply((1e4/library[indices])[:,None]).tocsr()
        x.data=np.log1p(x.data)
        for spec in MF[MF.cell_type.eq(ct)].itertuples():
            weight_path=Path(spec.source)
            if not weight_path.is_file():
                weight_path=BASE.joinpath(*weight_path.parts[weight_path.parts.index("resources"):]) if "resources" in weight_path.parts else BASE/weight_path
            coeff=pd.read_csv(weight_path,index_col=0)
            intercept=coeff.loc['intercept'].to_numpy(copy=True)
            coeff=coeff.drop('intercept').loc[lambda q:q.ne(0).any(axis=1)]
            present=genes.isin(coeff.index)&~genes.duplicated(keep=False)
            miss=coeff.index.difference(genes[present])
            if len(miss):
                imp=pd.read_csv(IMP/f'{spec.variant}_{ct}.csv',usecols=miss)
                intercept+=imp[miss].iloc[0].to_numpy()@coeff.loc[miss].to_numpy()
            scores=(x[:,present]@coeff.loc[genes[present]].to_numpy()+intercept).mean(axis=1)
            error=None
            if spec.variant=='sc':
                error=np.max(np.abs(scores-d.clock_age.to_numpy()))
                print(cohort,ct,'baseline max abs diff',error,flush=True)
            for donor,pos in d.groupby('donor').indices.items():
                val=scores[pos]
                pred=val.mean()
                # A linear clock commutes with averaging logged expression. Same folds and draws.
                if spec.variant=='pseudobulk_celltype_bootstrapped' and len(val)>SIZES[ct]:
                    token=f'20261121/{cohort}/{ct}/{donor}'.encode()
                    rng=np.random.default_rng(int.from_bytes(sha256(token).digest()[:8],'little'))
                    pred=np.mean([rng.choice(val,size=SIZES[ct],replace=False).mean() for _ in range(100)])
                rows.append(dict(cohort=cohort,cell_type=ct,model=spec.variant,donor=donor,
                                 age=d.age.iloc[pos[0]],n_nuclei=len(pos),prediction=pred,
                                 features=len(coeff),matched=present.sum(),orig_sc_max_error=error))
    out=OUT/'results'
    out.mkdir(exist_ok=True)
    pd.DataFrame(rows).to_csv(out/f'mural_{cohort}.tsv',sep='\t',index=False)

if __name__=='__main__':
    for cohort in sys.argv[1:] or ['GSE190452','Hodge']:
        run(cohort)
