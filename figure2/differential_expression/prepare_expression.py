import os
from pathlib import Path
import numpy as np,pandas as pd,scipy.sparse as sp,scipy.io as sio,gzip,csv,zipfile,json
P=Path(os.environ['CLOCK_DATA_ROOT']);O=P/'tf_clock_20261117';D=O/'data';D.mkdir(exist_ok=True,parents=True);(O/"provenance").mkdir(exist_ok=True)
cts=['Astrocytes','Excitatory_Neurons']
features=pd.read_csv(P/'clock_gene_epilepsy/clock_features.tsv.gz',sep='\t')
tfs=set((P/'completion_20261106/resources/scenic/allTFs_hg38.txt').read_text().split())
family=pd.concat([pd.DataFrame({'gene':sorted(tfs),'family':'TF','cell_type':ct}) for ct in cts]+[features[features.cell_type.isin(cts)][['gene','cell_type']].assign(family='clock')])
family.to_csv(O/'provenance/fixed_gene_families.tsv',sep='\t',index=False)
def export(co,ct,X,genes,meta):
    cand=family[family.cell_type==ct].gene.unique(); sel=np.flatnonzero(genes.isin(cand))
    folder=D/(co+'_'+ct);folder.mkdir(exist_ok=True)
    with gzip.open(folder/'expression.mtx.gz','wb') as f:sio.mmwrite(f,X[:,sel].T)
    pd.DataFrame({'gene':genes[sel]}).to_csv(folder/'genes.tsv',sep='\t',index=False)
    meta.to_csv(folder/'cells.tsv',sep='\t',index=False)
    print('EXPORTED',co,ct,X.shape,'candidate genes',len(sel),flush=True)
for ct in cts:
    blocks=[];md=[]
    clinical=pd.read_csv(P/'singlecell_mixedlm_20261115/tables/GSE190452_cells.csv.gz')
    for path in sorted((P/'data').glob('GSM*_cells.tsv.gz')):
        donor=path.name.split('_')[0]; m=pd.read_csv(path,sep='\t',index_col=0);ix=np.flatnonzero(m.clock_cell_type==ct)
        x=sp.load_npz(P/'data'/f'{donor}_lognorm.npz')[ix];genes=pd.Index(pd.read_csv(P/'data'/f'{donor}_genes.tsv',header=None)[0]);blocks.append(x)
        cc=clinical[clinical.donor==donor].iloc[0]
        md.append(pd.DataFrame({'cell_id':m.index[ix],'donor':donor,'age':cc.age,'sex':cc.sex,'case':cc.case,'n_genes':np.asarray((x>0).sum(1)).ravel()}))
    export('GSE190452',ct,sp.vstack(blocks).tocsr(),genes,pd.concat(md))

# Exact original Hodge exon + intron counts; all target-class nuclei retained.
H=P/'age_gap_cohorts/Hodge';clinical=pd.read_csv(P/'singlecell_mixedlm_20261115/tables/Hodge_cells.csv.gz')
selmeta=clinical[clinical.cell_type.isin(cts)].copy();annotation=pd.read_csv(H/'human_MTG_2018-06-14_genes-rows.csv',dtype={'entrez_id':str});genes=pd.Index(annotation.gene.astype(str))
assert genes.is_unique
if not (D/'Hodge_counts.npz').exists():
    mat=np.zeros((len(selmeta),len(genes)),dtype=np.int32);tot=np.zeros(len(selmeta),dtype=np.int64)
    with zipfile.ZipFile(H/'verified_counts.zip') as z:
        for name in [n for n in z.namelist() if n.endswith('-matrix.csv')]:
            with z.open(name) as f:
                ids=next(csv.reader([f.readline().decode('utf-8-sig')]))[1:];ix=pd.Index(ids).get_indexer(selmeta.cell_id);assert (ix>=0).all()
                for j,line in enumerate(f):
                    gene,vals=line.split(b',',1);assert gene.decode().strip('"')==annotation.entrez_id.iloc[j]
                    row=np.fromstring(vals,sep=',',dtype=np.int32)[ix];mat[:,j]+=row
                    if not genes[j].upper().startswith('ERCC-'):tot+=row
            print('HODGE READ',name,flush=True)
    sp.save_npz(D/'Hodge_counts.npz',sp.csr_matrix(mat));np.save(D/'Hodge_totals.npy',tot)
else: mat=sp.load_npz(D/'Hodge_counts.npz');tot=np.load(D/'Hodge_totals.npy')
mat=sp.csr_matrix(mat);selmeta['n_genes']=np.asarray((mat>0).sum(1)).ravel();selmeta.sex=selmeta.sex.replace({'M':'Male','F':'Female'})
norm=sp.diags(1e4/tot)@mat;norm.data=np.log1p(norm.data);norm=norm.tocsr()
for ct in cts:
    ix=np.flatnonzero(selmeta.cell_type==ct);m=selmeta.iloc[ix]
    export('Hodge',ct,norm[ix],genes,m[['cell_id','donor','age','sex','case','n_genes']])
    pb=[]
    for donor,sub in m.groupby('donor'):
        pos=np.flatnonzero((selmeta.cell_type==ct)&(selmeta.donor==donor));pb.append(pd.Series(np.asarray(mat[pos].sum(0)).ravel(),index=genes,name=donor))
    pd.DataFrame(pb).T.to_csv(D/f'Hodge_{ct}_pseudobulk.tsv.gz',sep='\t')
print('EXPRESSION_COMPLETE',flush=True)
