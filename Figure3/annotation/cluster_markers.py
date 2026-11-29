from joint import *

def summarize():
    md=read(D/'cells.tsv.gz')
    cl=read(R/'primary_clusters.tsv.gz')
    assert np.array_equal(md.cell_id,cl.cell_id)
    levels,labels=np.unique(cl['r0.3'],return_inverse=True)
    genes=read(D/'genes.tsv').gene
    sums=np.zeros((len(levels),len(genes)))
    present=np.zeros_like(sums)
    for lo,hi,x in blocks():
        agg=sparse.csr_matrix((np.ones(hi-lo),(labels[lo:hi],np.arange(hi-lo))),shape=(len(levels),hi-lo))
        x=x.multiply((1e4/md.depth.values[lo:hi])[:,None]).tocsr()
        x.data=np.log1p(x.data)
        sums+=(agg@x).toarray()
        x.data[:]=1
        present+=(agg@x).toarray()
    n=np.bincount(labels)
    rows=[]
    for i,cluster in enumerate(levels):
        other=n.sum()-n[i]
        delta=sums[i]/n[i]-(sums.sum(0)-sums[i])/other
        rows.append(pd.DataFrame(dict(cluster=cluster,gene=genes,delta_mean_log1p=delta,pct_in=100*present[i]/n[i],pct_other=100*(present.sum(0)-present[i])/other)).sort_values('delta_mean_log1p',ascending=False))
    out=pd.concat(rows,ignore_index=True)
    save(out,'all_gene_cluster_evidence.tsv.gz');save(out.groupby('cluster').head(20),'top20_descriptive_cluster_markers.tsv')
if __name__=='__main__':summarize()
