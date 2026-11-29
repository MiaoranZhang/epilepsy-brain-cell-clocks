"""Only author-annotated excitatory nuclei, raw counts, one row per donor.
No custom cell-count, gene-count or expression-prevalence thresholds.
"""
from pathlib import Path
import os
import xml.etree.ElementTree as ET
import sys,json,hashlib,time
import pandas as pd,numpy as np,h5py
from scipy import sparse as sp
from anndata.io import read_elem
P=Path(os.environ["CLOCK_DATA_ROOT"]).expanduser().resolve();O=P/'pooled_JUND_author_Exc_20261117'
for key in ('data', 'provenance'):
    (O/key).mkdir(parents=True, exist_ok=True)
def get_hodge_clinical():
    columns = {"Specimen ID": "donor", "Age": "age", "Sex": "sex", "Reason for Surgery": "indication"}
    for table in ET.parse(P/'age_gap_cohorts/Hodge/paper.xml').findall(".//table"):
        rows = [[" ".join(cell.itertext()).strip() for cell in row] for row in table.findall(".//tr")]
        if not rows or not set(columns).issubset(rows[0]):
            continue
        frame = pd.DataFrame(rows[1:], columns=rows[0]).rename(columns=columns)
        frame["case"] = frame.indication.str.contains("epilepsy", case=False).astype(int)
        frame["age"] = pd.to_numeric(frame.age)
        assert len(frame)==8 and frame.case.sum()==4
        return frame
    raise KeyError("Hodge donor table")
aliases=pd.read_csv(P/'metadata/GSE190452_clock_gene_name_mapping.tsv',sep='\t').set_index('feature_id').clock_feature_name
subclasses=['L23IT','L4IT','L5IT','L5ET','L6IT','L6ITCar3','L6CT','L56NP','L6b']
def read_names(f,var_key):
 v=read_elem(f[var_key]);ids=pd.Series(v.index.astype(str),index=v.index)
 fallback=v.feature_name.astype(str) if 'feature_name' in v else ids
 mapped=ids.map(aliases);names=mapped.fillna(fallback)
 # Distinct unmapped loci may share a generic symbol. Keep their stable IDs;
 # never merge them into a uniquely mapped clock feature with the same name.
 ambiguous=names.duplicated(keep=False)&mapped.isna()
 names.loc[ambiguous]=ids.loc[ambiguous]
 if names.duplicated().any():raise ValueError('Ambiguous gene mapping: '+','.join(names[names.duplicated()].tolist()))
 pd.DataFrame({'feature_id':ids,'author_feature_name':fallback,'analysis_gene':names,'mapped_to_clock_reference':mapped.notna(),'ambiguous_symbol_kept_as_stable_ID':ambiguous}).to_csv(O/'provenance'/('gene_mapping_'+Path(f.filename).stem+'.tsv.gz'),sep='\t',index=False)
 return pd.Index(names)

hodge=get_hodge_clinical().set_index('donor')
hm=pd.read_csv(P/'age_gap_cohorts/human_variation/input_files/human_variation_file_manifest_220624.csv')
hm=hm.rename(columns={'external_donor_name':'donor','Age':'age','Sex':'sex','Disease':'indication','ROI':'region'})
hm=hm[hm.use & hm.indication.isin(['Epilepsy','Tumor','Tumor and epilepsy'])].copy()
hm['case']=hm.indication.str.contains('epilepsy',case=False).astype(int)
hm['tumor']=hm.indication.str.contains('tumor',case=False).astype(int)
overlap=sorted(set(hm.donor)&set(hodge.index))
pd.DataFrame({'donor':overlap,'retained_cohort':'Hodge','excluded_cohort':'HVS','reason':'same donor identifier, avoid duplicate biological replicate'}).to_csv(O/'provenance/overlapping_donors.tsv',sep='\t',index=False)
hm=hm[~hm.donor.isin(overlap)].set_index('donor');hm['cohort']='HVS';hm['schizophrenia']=0
hm['sampling']='surgical';hm['case_definition']='clinical manifest contains epilepsy; controls labelled Tumor'
hodge['region']='MTG';hodge['cohort']='Hodge';hodge['schizophrenia']=0
hodge['tumor']=hodge.indication.str.contains('tumor',case=False).astype(int)
hodge['sampling']=np.where(hodge.case==1,'surgical','postmortem');hodge['case_definition']='original donor clinical table'

def aggregate_file(path,key,var_key,obs,mask,donor_order,genes):
 """Sum raw CSR rows by donor; stream blocks without per-cell normalization."""
 donors=pd.Index(donor_order);mapdon=donors.get_indexer(obs.donor_id.astype(str))
 keep=mask & (mapdon>=0);n=np.bincount(mapdon[keep],minlength=len(donors))
 with h5py.File(path) as f:
  names=read_names(f,var_key);pos=names.get_indexer(genes);assert (pos>=0).all()
  g=f[key];assert g.attrs['encoding-type']=='csr_matrix'
  ptr=g['indptr'][:];result=np.zeros((len(donors),len(genes)),dtype=np.int64)
  raw_totals=np.zeros(len(donors),dtype=np.float64)
  for i in range(0,len(obs),8192):
   j=min(i+8192,len(obs));sel=np.flatnonzero(keep[i:j])
   if not len(sel):continue
   l,r=ptr[i],ptr[j]
   x=sp.csr_matrix((g['data'][l:r],g['indices'][l:r],ptr[i:j+1]-l),shape=(j-i,len(names)))[sel]
   assert np.isfinite(x.data).all() and (x.data>=0).all() and np.allclose(x.data,np.rint(x.data))
   A=sp.csr_matrix((np.ones(len(sel),dtype=np.int64),(mapdon[i:j][sel],np.arange(len(sel)))),shape=(len(donors),len(sel)))
   result+=(A@x[:,pos].astype(np.int64)).toarray()
   raw_totals+=np.asarray(A@np.asarray(x.sum(1)).ravel()).ravel()
 return result,n,raw_totals

if not (O/'data/HVS_counts.tsv.gz').exists():
 gene_sets=[];feature_rows=[]
 for sub in subclasses:
  with h5py.File(P/f'age_gap_cohorts/HVS/{sub}.h5ad') as f:
   gs=read_names(f,'raw/var');gene_sets.append(set(gs));feature_rows.append({'subclass':sub,'n_genes':len(gs)})
 common=sorted(set.intersection(*gene_sets))
 pd.DataFrame(feature_rows).to_csv(O/'provenance/HVS_feature_spaces.tsv',sep='\t',index=False)
 pd.DataFrame({'gene':sorted(set.union(*gene_sets)),'present_all_nine_subclasses':[g in set(common) for g in sorted(set.union(*gene_sets))]}).to_csv(O/'provenance/HVS_gene_availability.tsv',sep='\t',index=False)
 print('HVS_GENE_INTERSECTION',len(common),flush=True)
 mat=np.zeros((len(hm),len(common)),dtype=np.int64);nc=np.zeros(len(hm),dtype=np.int64);rt=np.zeros(len(hm))
 counts=[]
 for sub in subclasses:
  path=P/f'age_gap_cohorts/HVS/{sub}.h5ad'
  with h5py.File(path) as f:obs=read_elem(f['obs'])
  keep=(obs['Class'].astype(str)=='Neuronal: Glutamatergic').to_numpy()
  assert keep.all() and obs.is_primary_data.all()
  mm,nn,rr=aggregate_file(path,'raw/X','raw/var',obs,keep,hm.index,common)
  mat+=mm;nc+=nn;rt+=rr
  counts.extend([{'donor':d,'subclass':sub,'n_nuclei':int(c)} for d,c in zip(hm.index,nn)])
  print('HVS_AGGREGATED',sub,int(nn.sum()),flush=True)
 md=hm[['age','sex','case','region','cohort','indication','tumor','schizophrenia','sampling','case_definition']].copy()
 md['n_nuclei']=nc;md['raw_count_total_available_features']=rt
 assert (md.n_nuclei>0).all()
 pd.DataFrame(mat.T,index=common,columns=hm.index).to_csv(O/'data/HVS_counts.tsv.gz',sep='\t',index_label='gene')
 md.to_csv(O/'data/HVS_donors.tsv',sep='\t',index_label='donor')
 pd.DataFrame(counts).to_csv(O/'provenance/HVS_donor_subclass_counts.tsv',sep='\t',index=False)

if not (O/'data/Hodge_counts.tsv.gz').exists():
 x=pd.read_csv(P/'tf_clock_20261117/data/Hodge_Excitatory_Neurons_pseudobulk.tsv.gz',sep='\t',index_col=0)
 assert x.index.is_unique and set(x.columns)==set(hodge.index)
 anno=pd.read_csv(P/'age_gap_cohorts/Hodge/human_MTG_2018-06-14_samples-columns.csv')
 aa=anno[anno['class']=='Glutamatergic'];counts=aa.groupby('donor').size()
 assert len(aa)==10525
 # Confirm reused sums correspond exactly to the original author's cell-class selection.
 cm=pd.read_csv(P/'tf_clock_20261117/data/Hodge_Excitatory_Neurons/cells.tsv',sep='\t')
 assert set(cm.cell_id)==set(aa.sample_name)
 x=x.loc[~x.index.str.upper().str.startswith('ERCC-')]
 x.to_csv(O/'data/Hodge_counts.tsv.gz',sep='\t',index_label='gene')
 md=hodge[['age','sex','case','region','cohort','indication','tumor','schizophrenia','sampling','case_definition']].copy()
 md['n_nuclei']=counts;md['raw_count_total_available_features']=x.sum(0)
 md.to_csv(O/'data/Hodge_donors.tsv',sep='\t',index_label='donor')
 print('HODGE_AGGREGATED',int(md.n_nuclei.sum()),flush=True)

if not (O/'data/HBCC_counts.tsv.gz').exists():
 path=P/'inhibitory_external/HBCC.h5ad'
 with h5py.File(path) as f:
  obs=read_elem(f['obs']);genes=read_names(f,'var')
 meta_cols=['donor_id','disease','sex','development_stage','Source','Schizophrenia']
 dd=obs[meta_cols].astype(str).drop_duplicates()
 assert dd.donor_id.is_unique
 dd['age']=dd.development_stage.str.extract(r'^(\d+)-year-old stage$')[0].astype(float)
 dd['case']=dd.disease.str.contains('epilepsy',case=False).astype(int)
 dd['schizophrenia']=(dd.Schizophrenia.str.lower().eq('yes')|dd.disease.str.contains('schizophrenia',case=False)).astype(int)
 dd.to_csv(O/'provenance/HBCC_all_donor_clinical.tsv',sep='\t',index=False)
 # Disease definitions, not numerical thresholds: normal, schizophrenia-only, epilepsy.
 prior_adults=pd.read_csv(P/'inhibitory_external/eligible_donors.tsv',sep='\t')
 # Reuse the existing adult cohort, rather than mixing infant development
 # with the adult epilepsy question. No new age or count cutoffs are chosen.
 include=(dd.disease.isin(['normal','schizophrenia'])|dd.case.eq(1))&dd.donor_id.isin(prior_adults.donor_id)
 dd.assign(included_existing_adult_cohort=include).to_csv(O/'provenance/HBCC_donor_inclusion.tsv',sep='\t',index=False)
 md=dd.loc[include].set_index('donor_id').copy();md.index.name='donor'
 assert md.age.notna().all()
 md['sex']=md.sex.map({'male':'M','female':'F'});assert md.sex.notna().all()
 md['cohort']='HBCC';md['region']='DLPFC';md['indication']=md.disease
 md['tumor']=0;md['sampling']='postmortem';md['case_definition']='author disease field contains epilepsy; normal and schizophrenia-only comparisons separated'
 keep=obs['class'].astype(str).eq('EN').to_numpy()
 mm,nn,rt=aggregate_file(path,'X','var',obs,keep,md.index,genes)
 md['n_nuclei']=nn;md['raw_count_total_available_features']=rt
 zero=md.index[md.n_nuclei==0];md=md[md.n_nuclei>0]
 pd.DataFrame({'donor':zero,'reason':'no author-annotated EN nuclei'}).to_csv(O/'provenance/HBCC_donors_without_EN.tsv',sep='\t',index=False)
 pd.DataFrame(mm.T,index=genes,columns=dd.loc[include].donor_id).loc[:,md.index].to_csv(O/'data/HBCC_counts.tsv.gz',sep='\t',index_label='gene')
 md.to_csv(O/'data/HBCC_donors.tsv',sep='\t',index_label='donor')
 print('HBCC_AGGREGATED',int(md.n_nuclei.sum()),'donors',len(md),flush=True)

inventory=[]
for co in ['HVS','Hodge','HBCC']:
 md=pd.read_csv(O/f'data/{co}_donors.tsv',sep='\t')
 if co=='Hodge':md['indication']=md.indication.fillna('Non-epileptic postmortem control')
 for (case,ind),s in md.groupby(['case','indication']):
  inventory.append({'cohort':co,'case':case,'clinical_group':ind,'donors':len(s),'n_nuclei':int(s.n_nuclei.sum()),'age_min':s.age.min(),'age_max':s.age.max()})
pd.DataFrame(inventory).to_csv(O/'provenance/cohort_inventory.tsv',sep='\t',index=False)
print(pd.DataFrame(inventory).to_string(index=False),flush=True)
