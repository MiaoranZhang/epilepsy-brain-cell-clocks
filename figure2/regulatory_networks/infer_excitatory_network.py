from pathlib import Path
import os,json,time,multiprocessing as mp
import numpy as np,pandas as pd,scipy.sparse as sp
import loompy
from arboreto.core import infer_partial_network,SGBM_KWARGS,EARLY_STOP_WINDOW_LENGTH
P=Path(os.environ['CLOCK_DATA_ROOT']);R=P/'tf_clock_20261117';S=P/'completion_20261106/resources/scenic'
out=R/'network_Excitatory_Neurons';out.mkdir(exist_ok=True,parents=True);parts=out/'per_target';parts.mkdir(exist_ok=True)
blocks=[];cells=[];audit=[]
for path in sorted((P/'data').glob('GSM*_cells.tsv.gz')):
    donor=path.name.split('_')[0];meta=pd.read_csv(path,sep='\t',index_col=0)
    idx=np.flatnonzero(meta.clock_cell_type.eq('Excitatory_Neurons'));x=sp.load_npz(P/'data'/f'{donor}_lognorm.npz')[idx]
    names=pd.read_csv(P/'data'/f'{donor}_genes.tsv',header=None)[0]
    if blocks:assert names.equals(genes)
    genes=names;blocks.append(x);cells.extend(meta.index[idx]);audit.append((donor,len(idx)))
X=sp.vstack(blocks).tocsc(); del blocks
assert genes.is_unique
constant=np.asarray(X.max(axis=0).toarray()==X.min(axis=0).toarray()).ravel()
use=np.flatnonzero(~constant);g=genes.iloc[use].to_numpy();X=X[:,use]
tfset=set((S/'allTFs_hg38.txt').read_text().split());ix=np.flatnonzero(np.isin(g,list(tfset)))
tf=list(g[ix]);M=X[:,ix].tocsc()
pd.DataFrame({'gene':genes,'constant':constant}).to_csv(out/'all_input_genes.tsv',sep='\t',index=False)
pd.DataFrame(audit,columns=['donor','n_cells']).to_csv(out/'donors.tsv',sep='\t',index=False)
print('start',X.shape,len(tf),flush=True)
if not (out/'expression.loom').exists():loompy.create(str(out/'expression.loom'),X.T,{'Gene':g.astype(str)},{'CellID':np.array(cells,dtype=str)})
def infer(i):
    f=parts/f'{i}.tsv';key=g[i]
    if not f.exists():
        y=X[:,i].toarray().ravel()
        v=infer_partial_network('GBM',SGBM_KWARGS,M,tf,key,y,False,EARLY_STOP_WINDOW_LENGTH,20261106)
        temp=f.with_suffix('.tmp');v.to_csv(temp,sep='\t',index=False);temp.replace(f)
    return i
prior=[];order=sorted(range(len(g)),key=lambda i:prior.index(g[i]) if g[i] in prior else 3)
with mp.get_context('fork').Pool(min(88,len(os.sched_getaffinity(0)))) as pool:
    for n,i in enumerate(pool.imap_unordered(infer,order,chunksize=1),1):
        if g[i] in prior or n%500==0:print(n,g[i],time.strftime('%H:%M:%S'),flush=True)
with (out/'adjacencies.tsv').open('w') as dest:
    dest.write('TF\ttarget\timportance\n')
    for i in range(len(g)):
        with (parts/f'{i}.tsv').open() as f: next(f);dest.writelines(f)
print('GRN_COMPLETE',flush=True)
