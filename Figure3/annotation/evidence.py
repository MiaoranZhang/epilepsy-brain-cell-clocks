from joint import *
from sklearn.metrics import adjusted_rand_score,normalized_mutual_info_score
from shutil import copy2
from scipy.spatial.distance import cdist
from sklearn.preprocessing import StandardScaler
def evidence():
    A=B/'exc_annotation_20261118';md=read(D/'cells.tsv.gz')
    old=read(A/'data/cells_clustered.tsv.gz');assert np.array_equal(old.cell_id,md.cell_id.iloc[:len(old)])
    g=pd.Index(read(A/'data/review_marker_genes.tsv').gene)
    raw=[np.load(A/'data/review_marker_counts.npy',mmap_mode='r')]
    for f in sorted((P/'data').glob('GSM*_cells.tsv.gz')):
        donor=f.name.split('_')[0];m=read(f,index_col=0)
        ids=np.flatnonzero(m.clock_cell_type.eq('Excitatory_Neurons'))
        assert np.array_equal(m.index[ids],md.loc[md.donor.eq(donor),'cell_id'])
        name=pd.Index(pd.read_csv(P/'data'/f'{donor}_genes.tsv',header=None)[0]);source=[('CTGF' if a=='CCN2' and a not in name else a) for a in g];ix=name.get_indexer(source)
        arr=np.full((len(ids),len(g)),np.nan,dtype='float32');x=sparse.load_npz(P/'data'/f'{donor}_lognorm.npz')[ids][:,ix[ix>=0]].toarray()
        arr[:,ix>=0]=np.rint(np.expm1(x)*(m.total_counts.values[ids,None]/1e4));raw.append(arr)
    raw=np.vstack(raw);assert raw.shape==(len(md),len(g))
    dot=read(A/'provenance/dotplot_marker_order.tsv')
    shared=pd.Index(read(D/'genes.tsv').gene)
    candidates=list(dot.gene)+['COBLL1','PLCH1','GRIK3','OLFML2B','EFTUD1P1','AMOTL1','ST18','ZNF536','COL5A2','HPCAL1','LYPD6B','SULF2','FOLH1B','SEMA3E','CRABP1']
    extra=pd.Index(list(dict.fromkeys(candidates))).difference(g,sort=False).intersection(shared,sort=False)
    supplement=np.empty((len(md),len(extra)),dtype='float32')
    for lo,hi,x in blocks():supplement[lo:hi]=x[:,shared.get_indexer(extra)].toarray()
    raw=np.column_stack([raw,supplement]);g=g.append(extra)
    assert set(dot.gene)<=set(g)
    norm=raw*(10000/md.depth.values[:,None])
    def has(gene):return raw[:,g.get_loc(gene)]>0
    diag={'neuron':has('SNAP25')&has('SYP'),'glut_neuron':(has('SYP')|has('SNAP25'))&has('SLC17A7'),'neuronal_glial':(has('SYP')|has('SNAP25'))&has('SLC17A7')&has('MOG')&has('PLP1'),'GABA':(has('GAD1')|has('GAD2'))&has('SLC32A1')}
    cluster=read(R/'primary_clusters.tsv.gz');assert np.array_equal(md.cell_id,cluster.cell_id)
    md['cluster']=cluster['r0.3'];md['unit']=md.cluster
    files=['requested_marker_inventory.tsv','dotplot_marker_order.tsv']
    for f in files:copy2(A/'provenance'/f,R/f)
    for grouping,filename in [(['cluster'],'marker_by_cluster.tsv'),(['cohort','cluster'],'marker_by_cohort_cluster.tsv'),(['sample','cluster'],'marker_by_donor_cluster.tsv.gz'),(['cohort'],'marker_coverage.tsv')]:
        rows=[]
        for keys,ix in md.groupby(grouping).indices.items():
            if not isinstance(keys,tuple):keys=(keys,)
            obs=raw[ix];n=np.isfinite(obs).sum(0);na=np.where(n>0,n,np.nan)
            q=pd.DataFrame({'gene':g,'n_cells':len(ix),'n_assayed':n,'pct_expressed':100*(obs>0).sum(0)/na,'mean_CP10K':np.nansum(norm[ix],axis=0,dtype=float)/na})
            for k,v in zip(grouping,keys):q[k]=v
            rows.append(q)
        table=pd.concat(rows,ignore_index=True);save(table,filename)
    dd=pd.DataFrame(diag);dd['cluster']=md.cluster
    save(dd.groupby('cluster').mean().reset_index(),'same_nucleus_codetection.tsv')
    census=md.groupby(['cluster','cohort','author_subclass','author_fine_type'],dropna=False).size().rename('n').reset_index()
    save(census,'source_label_crosswalk.tsv')
    save(md.groupby(['cluster','cohort']).agg(n=('cell_id','size'),donors=('sample','nunique'),median_depth=('depth','median')).reset_index(),'cohort_cluster_counts.tsv')
    q=read(R/'marker_by_cluster.tsv').pivot(index='cluster',columns='gene',values='mean_CP10K')
    ref=read(A/'results/dotplot_subtypes.tsv').pivot(index='identity',columns='gene',values='mean_CP10K')
    names=q.columns.intersection(ref.columns)
    sim=1-cdist(StandardScaler().fit_transform(np.log1p(q[names])),StandardScaler().fit_transform(np.log1p(ref[names])),metric='correlation')
    ct=pd.DataFrame(sim,columns=ref.index,index=q.index);ct.to_csv(R/'project_reference_similarity.tsv',sep='\t')
    desc=md.groupby('cluster').agg(n=('cell_id','size'),donors=('sample','nunique'),cohorts=('cohort','nunique'));desc['RNA_profile']=ct.idxmax(axis=1)
    desc['second']=ct.apply(lambda r:r.nlargest(2).index[1],axis=1)
    for co in ['HVS','HBCC','Hodge']:
        aa=md[md.cohort.eq(co)];col='author_fine_type' if co=='Hodge' else 'author_subclass'
        def top(v):
            y=v.value_counts(normalize=True).head(2);return ', '.join(f'{k} {w:.0%}' for k,w in y.items())
        desc[co]=aa.groupby('cluster')[col].agg(top)
    desc['GSE_fraction']=md.cohort.eq('GSE190452').groupby(md.cluster).mean()
    dot=read(R/'dotplot_marker_order.tsv');piv=q[dot.gene];z=(np.log1p(piv)-np.log1p(piv).mean())/np.log1p(piv).std()
    desc['topMarkers']=z.apply(lambda r:' '.join(r.nlargest(6).index),axis=1)
    desc.to_csv(R/'review_input.tsv',sep='\t')
    # Later finalize uses only frozen cluster calls, including unresolved labels.
    np.save(D/'raw_marker.npy',raw)
    print(desc.to_string(),flush=True)
if __name__=='__main__':evidence()
