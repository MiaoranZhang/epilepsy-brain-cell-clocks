"""Apply Xie scAgeClock frozen weights to the expression counts and aggregate."""
import argparse
import ast
import hashlib
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse, stats
import torch

CELL_TYPES = {'Astrocytes':'astrocyte','Excitatory_Neurons':'glutamatergic neuron',
              'Inhibitory_Neurons':'GABAergic neuron','Microglia':'microglial cell',
              'Oligodendrocytes':'oligodendrocyte','OPCs':'oligodendrocyte precursor cell'}
ASSAYS = {'GSE190452':"10x 3' v3",'Hodge':'Smart-seq v4'}

def load_net(repo):
    # Use the authors' three inference classes verbatim. Training-only optional
    # modules import CatBoost, XGBoost and backed DataLoaders even at inference.
    path=repo/'scageclock/model/GatedMultiheadAttention.py'
    names={'FeatureGate','MultiheadAttention','GatedMultiheadAttentionFCNet'}
    module=ast.parse(path.read_text())
    module.body=[n for n in module.body if isinstance(n,ast.ClassDef) and n.name in names]
    assert {n.name for n in module.body}==names
    ns={'torch':torch, 'nn':torch.nn, 'np':np}
    exec(compile(module,str(path),'exec'),ns)
    net=ns['GatedMultiheadAttentionFCNet'](cat_cardinalities=[21,664,52,3],
        num_numeric_features=19234, projection_dim=512,prediction_hidden_sizes=[256,128],
        l1_lambda=.1,l2_lambda=.5,num_heads=8,dropout_prob=.2)
    weights=repo/'data/trained_models/scAgeClock_GMA_model_state_dict.pth'
    tree=json.loads((repo/'tree.json').read_text())
    item=next(e for e in tree['tree'] if e['path']==str(weights.relative_to(repo)))
    data=weights.read_bytes()
    assert hashlib.sha1(f'blob {len(data)}\0'.encode()+data).hexdigest()==item['sha']
    net.load_state_dict(torch.load(weights,map_location='cpu',weights_only=True),strict=True)
    net.eval()
    return net

def build_features(row_dir, cohort, repo, model_genes):
    genes=pd.read_csv(row_dir/'genes.tsv',sep='\t',keep_default_na=False)['gene']
    cells=pd.read_csv(row_dir/'cells.tsv.gz',sep='\t')
    raw=sparse.load_npz(row_dir/'counts.npz').astype(np.float32)
    assert raw.shape==(len(cells),len(genes)) and cells.cell_id.is_unique
    assert model_genes.is_unique
    idx=model_genes.get_indexer(genes)
    # Exact symbol match; deterministic summation in case of repeated source symbols.
    # Blank model features stay zero, in original author order.
    matched=np.flatnonzero(idx>=0)
    alignment=sparse.csr_matrix((np.ones(len(matched),np.float32),(matched,idx[matched])),
        shape=(len(genes),len(model_genes)))
    counts=np.asarray(raw.sum(1)).ravel()
    norm_target=np.median(counts[counts>0])
    X=(raw@alignment).multiply((norm_target/np.where(counts==0,1,counts))[:,None]).tocsr()
    np.log1p(X.data,out=X.data)
    assert np.isfinite(X.data).all()
    def code(values,feature):
        s=pd.read_csv(repo/f'data/metadata/categorical_features_index/{feature}_numeric_index.tsv',sep='\t')
        result=values.map(s.set_index('categorical_value')['numeric_index'])
        if result.isna().any(): raise ValueError((feature,values[result.isna()].unique()))
        return result.to_numpy()
    cat=np.column_stack([code(pd.Series(ASSAYS[cohort],index=cells.index),'assay'),
        code(cells.cell_type.map(CELL_TYPES),'cell_type'),
        code(pd.Series('brain',index=cells.index),'tissue_general'),
        code(cells.sex.str.lower().replace({'m':'male','f':'female'}),'sex')]).astype(np.float32)
    audit={'cohort':cohort,'n_nuclei':len(cells),'n_raw_features':len(genes),
        'n_model_genes':len(model_genes),'n_matched_genes':int(np.unique(idx[matched]).size),
        'n_duplicate_mapped_symbols':int(len(matched)-np.unique(idx[matched]).size),
        'median_library_size':float(norm_target),'assay':ASSAYS[cohort]}
    return X,cat,cells,audit

def summarize(df):
    out=[]
    for (cohort,group),g in df.groupby(['cohort','cell_type'],sort=True):
        rho,p=stats.pearsonr(g.age,g.predicted_age)
        out.append({'cohort':cohort,'cell_type':group,'n':len(g),'r':rho,'p':p})
    return pd.DataFrame(out)

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('root',type=Path, nargs='?', default=Path(os.environ['CLOCK_DATA_ROOT']) / 'brain_clock_benchmark_20261121')
    opt=parser.parse_args()
    repo=opt.root/'models/scageclock'
    final=opt.root/'results/scageclock';final.mkdir(parents=True,exist_ok=True)
    daily=opt.root/'intermediate/scageclock';daily.mkdir(parents=True,exist_ok=True)
    model=load_net(repo)
    torch.set_num_threads(12)
    model_genes=pd.Index(pd.read_csv(repo/'data/metadata/h5ad_var.tsv',sep='\t')['h5ad_var'].iloc[4:])
    assert len(model_genes)==19234
    frames=[]; audits=[]
    for cohort in ASSAYS:
        X,cat,obs,qa=build_features(opt.root/'inputs'/cohort,cohort,repo,model_genes)
        print(qa,flush=True)
        age=np.empty(len(obs),dtype=np.float32)
        with torch.inference_mode():
            for i in range(0,len(obs),256):
                j=min(i+256,len(obs))
                features=np.concatenate([cat[i:j],X[i:j].toarray()],axis=1)
                age[i:j]=model(torch.from_numpy(features)).flatten().numpy()
        assert np.isfinite(age).all()
        obs=obs.assign(cohort=cohort,predicted_age=age)
        frames.append(obs);audits.append(qa)
        obs[['cell_id','donor','age','cell_type','predicted_age']].to_csv(
            daily/f'{cohort}_scAgeClock_GMA.tsv.gz', sep='\t',index=False)
    df=pd.concat(frames)
    donors=df.groupby(['cohort','cell_type','donor','age'],as_index=False).agg(
        predicted_age=('predicted_age','mean'),n_nuclei=('cell_id','size'))
    donors.to_csv(final/'scAgeClock_donor_predictions.tsv',sep='\t',index=False)
    summarize(donors).to_csv(final/'scAgeClock_donor_pearson.tsv',sep='\t',index=False)
    summarize(df).rename(columns={'p':'naive_p'}).to_csv(final/'scAgeClock_nuclei_pearson.tsv',sep='\t',index=False)
    pd.DataFrame(audits).to_csv(final/'scAgeClock_features.tsv',sep='\t',index=False)
    print(summarize(donors).to_string(index=False),flush=True)

if __name__=='__main__':
    main()
