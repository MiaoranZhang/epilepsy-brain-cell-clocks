import os
from pathlib import Path
import numpy as np
import pandas as pd

P = Path(os.environ['CLOCK_DATA_ROOT'])
manifest = pd.read_csv(P/'audit/clock_model_manifest.tsv', sep='\t').query("variant=='sc'").set_index('cell_type')
impdir = P/'resources/brain_clock/repository/Application of aging clocks to external data/imputation_data'

def weight_path(value):
    path = Path(value)
    if path.is_file():
        return path
    # The released project manifest can contain paths relative to the original archive.
    if 'resources' in path.parts:
        return P.joinpath(*path.parts[path.parts.index('resources'):])
    return P / path

def clock(ct,genes):
    coef=pd.read_csv(weight_path(manifest.loc[ct,"source"]),index_col=0)
    intercept=coef.loc["intercept"].to_numpy().copy()
    coef=coef.drop(index="intercept")
    coef=coef.loc[coef.ne(0).any(axis=1)]
    # Keep one-to-one identifiers; missing model genes use the published mean.
    index=pd.Index(genes)
    present=~index.duplicated(keep=False)&index.isin(coef.index)
    pos=np.flatnonzero(present)
    missing=coef.index.difference(index[pos])
    imp=pd.read_csv(impdir/f"sc_{ct}.csv")
    if len(missing):
        intercept+=imp[missing].to_numpy().reshape(-1)@coef.loc[missing].to_numpy()
    return pos,coef.loc[index[pos]].to_numpy(),intercept,len(coef),len(missing)
