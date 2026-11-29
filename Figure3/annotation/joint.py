from pathlib import Path
import os
import numpy as np,pandas as pd
from scipy import sparse
from sklearn.utils.extmath import randomized_svd
from scipy.stats import rankdata
import json,time
P=Path(os.environ["CLOCK_DATA_ROOT"]).expanduser().resolve()
B=P/'pooled_JUND_author_Exc_20261117'
O=P/'joint_exc_20261118'
R=O/'results';D=O/'data'
for folder in (R,D):folder.mkdir(parents=True,exist_ok=True)
def read(path,**kw):return pd.read_csv(path,sep='\t',**kw)
def save(x,n):x.to_csv(R/n,sep='\t',index=False)
def blocks():
    ptr=np.load(D/'p.npy',mmap_mode='r');idx=np.memmap(D/'i.bin',mode='r',dtype='int32');val=np.memmap(D/'x.bin',mode='r',dtype='float32')
    g=len(read(D/'genes.tsv'))
    for lo in range(0,len(ptr)-1,4096):
        hi=min(len(ptr)-1,lo+4096);a,b=ptr[lo],ptr[hi]
        yield lo,hi,sparse.csr_matrix((val[a:b],idx[a:b],(ptr[lo:hi+1]-a).astype('int32')),shape=(hi-lo,g))
def prepare():
    base=B/'loo_umap_20261117/data'
    old=read(base/'cells.tsv.gz');g0=pd.Index(read(base/'shared_genes.tsv').gene)
    root=P/'data';gs=sorted(root.glob('GSM*_cells.tsv.gz'));genes=g0
    for f in gs:genes=genes.intersection(pd.read_csv(root/(f.name.split('_')[0]+'_genes.tsv'),header=None)[0],sort=False)
    assert len(genes)==16420
    pd.DataFrame({'gene':genes}).to_csv(D/'genes.tsv',sep='\t',index=False)
    ptr=np.memmap(base/'shared_counts_p.bin',mode='r',dtype='int32');idx=np.memmap(base/'shared_counts_i.bin',mode='r',dtype='int32');val=np.memmap(base/'shared_counts_x.bin',mode='r',dtype='float32')
    offsets=[np.array([0],dtype='int64')];depth=[];parts=[]
    with open(D/'x.bin','wb') as xf,open(D/'i.bin','wb') as inf:
        def append(x):
            x=x.tocsr();x.eliminate_zeros();x.sort_indices()
            x.data.astype('float32').tofile(xf);x.indices.astype('int32').tofile(inf)
            offsets.append(offsets[-1][-1]+x.indptr[1:].astype('int64'));depth.append(np.asarray(x.sum(axis=1)).ravel())
        for lo in range(0,len(old),4096):
            hi=min(len(old),lo+4096);a,b=ptr[lo],ptr[hi];raw=sparse.csr_matrix((val[a:b],idx[a:b],ptr[lo:hi+1]-a),shape=(hi-lo,len(g0)))
            append(raw[:,g0.get_indexer(genes)])
        parts.append(old[['cell_id','sample','donor','cohort','author_subclass','author_fine_type']])
        for f in gs:
            donor=f.name.split('_')[0];m=read(f,index_col=0);m=m[m.clock_cell_type.eq('Excitatory_Neurons')]
            original=read(f,index_col=0);ii=original.index.get_indexer(m.index)
            sourcegenes=pd.Index(pd.read_csv(root/(donor+'_genes.tsv'),header=None)[0]);x=sparse.load_npz(root/(donor+'_lognorm.npz'))[ii].astype('float64')
            x.data=np.expm1(x.data);x=x.multiply(m.total_counts.values[:,None]/1e4).tocsr()
            assert np.max(abs(x.data-np.rint(x.data)))<.1
            x.data=np.rint(x.data);assert np.array_equal(np.asarray(x.sum(1)).ravel(),m.total_counts.values)
            append(x[:,sourcegenes.get_indexer(genes)])
            parts.append(pd.DataFrame(dict(cell_id=m.index,sample='GSE190452__'+donor,donor=donor,cohort='GSE190452',author_subclass='not available; project Exc selection',author_fine_type='not available')))
    md=pd.concat(parts,ignore_index=True);md['depth']=np.concatenate(depth);assert len(md)==357621 and md.cell_id.is_unique and (md.depth>0).all()
    np.save(D/'p.npy',np.concatenate(offsets));md.to_csv(D/'cells.tsv.gz',sep='\t',index=False)
    print('JOINT_COUNTS',len(md),len(genes),flush=True)
def pca():
    md=read(D/'cells.tsv.gz');genes=read(D/'genes.tsv').gene;co=pd.Categorical(md.cohort);k=len(co.categories)
    sums=np.zeros((k,len(genes)));squares=sums.copy()
    for lo,hi,x in blocks():
        for j in np.unique(co.codes[lo:hi]):
            z=x[co.codes[lo:hi]==j].astype(float);sums[j]+=np.asarray(z.sum(0)).ravel();z.data**=2;squares[j]+=np.asarray(z.sum(0)).ravel()
    n=np.bincount(co.codes)[:,None];mu=sums/n;var=np.maximum(squares/n-mu**2,0)
    # Within each cohort, rank overdispersion relative to genes of similar mean abundance.
    ranks=[]
    for m,v in zip(mu,var):
        order=np.argsort(m);score=np.zeros(len(m))
        for ids in np.array_split(order,20):
            disp=np.log1p(v[ids]/np.maximum(m[ids],1e-12));score[ids]=(disp-disp.mean())/max(disp.std(),1e-12)
        ranks.append(rankdata(-score))
    hv=np.sort(np.argsort(np.mean(ranks,axis=0))[:3000]);save(pd.DataFrame({'gene':genes.iloc[hv],'mean_rank':np.mean(ranks,axis=0)[hv]}),'embedding_features.tsv')
    X=np.empty((len(md),len(hv)),dtype='float32')
    for lo,hi,x in blocks():
        X[lo:hi]=np.log1p(x[:,hv].toarray()*(1e4/md.depth.values[lo:hi])[:,None])
    mean=X.mean(axis=0,dtype='float64')
    variance=np.zeros(len(hv))
    for lo in range(0,len(md),8192):variance+=((X[lo:lo+8192]-mean)**2).sum(0)
    scale=np.sqrt(variance/len(md));X-=mean.astype('float32');X/=np.where(scale>0,scale,1).astype('float32');np.minimum(X,10,out=X)
    U,s,V=randomized_svd(X,n_components=30,n_iter=4,random_state=20261118)
    pd.DataFrame(U*s).to_csv(D/'pc.tsv',sep='\t',index=False)
    print('JOINT_PCA_COMPLETE',flush=True)
if __name__=='__main__':
    prepare();pca()
