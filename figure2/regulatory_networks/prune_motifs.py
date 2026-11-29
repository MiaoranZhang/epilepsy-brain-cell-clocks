from pathlib import Path
import os,sys,time,subprocess,json
import numpy as np,pandas as pd,h5py
from pyscenic.cli.utils import load_signatures
P=Path(os.environ['CLOCK_DATA_ROOT']);O=P/'tf_clock_20261117';N=O/'network_Excitatory_Neurons';S=P/'completion_20261106/resources/scenic'
if not (N/'adjacencies.tsv').exists():
    raise FileNotFoundError('Run infer_excitatory_network.py before motif pruning.')
if not (N/'adjacencies_corr.tsv').exists():
    with h5py.File(N/'expression.loom') as h:
        X=h['matrix'][:].astype(np.float64);g=pd.Index(h['row_attrs/Gene'][:].astype(str))
    X-=X.mean(1)[:,None];X/=np.sqrt((X*X).sum(1))[:,None]
    a=pd.read_csv(N/'adjacencies.tsv',sep='\t');ti=g.get_indexer(a.TF);gi=g.get_indexer(a.target);rho=np.empty(len(a))
    for block in np.array_split(np.unique(ti),48):
        dots=X[block]@X.T;pos=np.flatnonzero(np.isin(ti,block));rho[pos]=dots[np.searchsorted(block,ti[pos]),gi[pos]]
    # Native pySCENIC rho cutoff, not an additional researcher-selected cutoff.
    a['rho']=rho;a['regulation']=(rho>.03).astype(int)-(rho<-.03).astype(int)
    a.to_csv(N/'adjacencies_corr.tsv',sep='\t',index=False);del X,a
    print('CORRELATIONS_COMPLETE',flush=True)
if not (N/'regulons.csv').exists() or (N/'regulons.csv').stat().st_size==0:
    cli=str(Path(sys.executable).with_name('pyscenic'))
    cmd=[cli,'ctx',str(N/'adjacencies_corr.tsv'),*[str(p) for p in sorted(S.glob('*.rankings.feather'))],
         '--annotations_fname',str(S/'motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl'),
         '--expression_mtx_fname',str(N/'expression.loom'),'--num_workers','12','-o',str(N/'regulons.partial.csv')]
    subprocess.run(cmd,check=True)
    (N/'regulons.partial.csv').replace(N/'regulons.csv')
regs=load_signatures(str(N/'regulons.csv'))
rr=[{'tf':g.transcription_factor,'name':g.name,'genes':dict(g.gene2weight)} for g in regs]
(N/'regulons.json').write_text(json.dumps(rr))
pd.DataFrame([dict(TF=r['tf'],program=r['name'],target=g,weight=w) for r in rr for g,w in r['genes'].items()]).to_csv(N/'all_regulon_edges.tsv.gz',sep='\t',index=False)
print('MOTIFS_COMPLETE',len(rr),flush=True)
