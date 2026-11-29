from joint import *
import hashlib
from sklearn.metrics import adjusted_rand_score,normalized_mutual_info_score
def finalize():
    cells=read(D/'cells.tsv.gz');ids=read(R/'primary_clusters.tsv.gz')
    assert np.array_equal(cells.cell_id,ids.cell_id)
    review=read(O/'cluster_review.tsv')
    assert review.cluster.is_unique and set(review.cluster)==set(ids['r0.3'])
    assert review[['identity','major','transmitter','reason','confidence_subtype','marker_support']].notna().all().all()
    freeze={'unit':'new joint graph cluster','skill':'zmr-neuron-markers v1.3.0','review_sha256':hashlib.sha256((O/'cluster_review.tsv').read_bytes()).hexdigest(),'cluster_sha256':hashlib.sha256((R/'primary_clusters.tsv.gz').read_bytes()).hexdigest()}
    (R/'annotation_freeze.json').write_text(json.dumps(freeze,indent=2))
    cells['cluster']=ids['r0.3'];cells=cells.merge(review,on='cluster',how='left',validate='many_to_one');cells['annotation_basis']='cluster_inherited';cells['rule_version']=freeze['skill']
    save(cells,'all_cell_identity.tsv.gz')
    # Summarize donor-to-donor enrichment for individual assignment markers, with no minimum cell counts.
    dme=read(R/'marker_by_donor_cluster.tsv.gz');dme['signal']=dme.mean_CP10K*dme.n_assayed
    total=dme.groupby(['sample','gene'])[['signal','n_assayed']].transform('sum')
    dme['rest']=(total.signal-dme.signal)/(total.n_assayed-dme.n_assayed).replace(0,np.nan)
    dme['comparable']=dme.rest.notna()&dme.mean_CP10K.notna();dme['higher']=(dme.mean_CP10K>dme.rest)&dme.comparable
    save(dme.groupby(['cluster','gene']).agg(donors_comparable=('comparable','sum'),donors_higher=('higher','sum')).reset_index(),'donor_marker_support.tsv')
    groups=review[['cluster','identity']];marker=read(R/'marker_by_cluster.tsv').merge(groups)
    marker['signal']=marker.mean_CP10K*marker.n_assayed;marker['positive']=marker.pct_expressed*marker.n_assayed/100
    summarized=marker.groupby(['identity','gene'])[['signal','positive','n_cells','n_assayed']].sum().reset_index()
    summarized['mean_CP10K']=summarized.signal/summarized.n_assayed.replace(0,np.nan);summarized['pct_expressed']=100*summarized.positive/summarized.n_assayed.replace(0,np.nan)
    save(summarized,'marker_by_subtype.tsv')
    old=read(B/'loo_umap_20261117/data/cells.tsv.gz')
    col=['cell_id','sample','age','sex','case','region','schizophrenia']
    sc=pd.read_csv(P/'singlecell_mixedlm_20261115/tables/GSE190452_cells.csv.gz');sc=sc[sc.cell_type.eq('Excitatory_Neurons')][['cell_id','donor']]
    cli=read(P/'GSE190452_user_confirmed_20261115/GSE190452_clinical_USER_CONFIRMED.tsv').set_index('donor_id')
    sc['sample']='GSE190452__'+sc.donor
    for k in ['age','sex','case']:sc[k]=sc.donor.map(cli[k])
    sc.sex=sc.sex.replace({'Male':'M','Female':'F'});sc['region']='neocortex';sc['schizophrenia']=0
    all_scores=pd.concat([old[col],sc[col]],ignore_index=True)
    assert all_scores.cell_id.is_unique and set(all_scores.cell_id)==set(cells.cell_id)
    cells=cells.merge(all_scores,on=['cell_id','sample'],validate='one_to_one');assert np.array_equal(cells.cell_id,ids.cell_id) and not cells[col].isna().any().any()
    good=cells[~cells.identity.str.contains('unresolved',case=False)].copy();good['subtype']=good.identity
    don=good.groupby(['sample','subtype'],sort=False).agg(donor=('donor','first'),cohort=('cohort','first'),age=('age','first'),sex=('sex','first'),case=('case','first'),region=('region','first'),schizophrenia=('schizophrenia','first'),n_cells=('cell_id','size')).reset_index()
    assert don.groupby('donor')['sample'].nunique().max()==1
    save(don,'donor_subtype_input.tsv')
    group=pd.MultiIndex.from_frame(don[['sample','subtype']]).get_indexer(pd.MultiIndex.from_arrays([cells['sample'],cells.identity]))
    genes=read(D/'genes.tsv').gene;counts=np.zeros((len(don),len(genes)),dtype='int64')
    for lo,hi,x in blocks():
        ix=group[lo:hi];sel=np.where(ix>=0)[0]
        ag=sparse.csr_matrix((np.ones(len(sel),dtype='int64'),(ix[sel],sel)),shape=(len(don),len(ix)))
        partial=(ag@x).tocoo();counts[partial.row,partial.col]+=partial.data.astype(np.int64)
    assert np.array_equal(counts.sum(1),good.groupby(['sample','subtype']).depth.sum().reindex(pd.MultiIndex.from_frame(don[['sample','subtype']])).to_numpy())
    pd.DataFrame(counts.T,index=genes).to_csv(D/'counts.tsv.gz',sep='\t');print('FROZEN AND AGGREGATED',len(cells),len(good),len(don),flush=True)
if __name__=='__main__':finalize()
