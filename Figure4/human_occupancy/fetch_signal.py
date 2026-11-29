"""Acquire unzoomed intervals with verified HTTP byte ranges."""
from pathlib import Path
import os
import gzip,re,concurrent.futures,sys,tempfile,importlib.util,json
import pandas as pd,requests
out=Path(os.environ["CLOCK_DATA_ROOT"]).expanduser().resolve() / "figure4" / "occupancy"
cache=out/'cache';cache.mkdir(parents=True, exist_ok=True)
previous=Path(__file__).resolve().parents[1]/'mouse_promoter'/'locus.py'
spec=importlib.util.spec_from_file_location('previous',previous);prev=importlib.util.module_from_spec(spec);spec.loader.exec_module(prev)
geo=gzip.open(out/'GSE292529_family.soft.gz','rt').read().split('^SAMPLE = ')[1:]
rows=[]
def attr(k,field):return re.search('!Sample_characteristics_ch1 = '+field+': (.*)',k)[1]
for k in geo:
 gsm=k.splitlines()[0];line=attr(k,'cell line')
 species=re.findall(r'^!Sample_organism_ch1 = (.*)',k,flags=re.M)
 pure=line in ['H1G1','H2-C'] and species==['Homo sapiens']
 hybrid=line in ['H2C2a_G11-1','H2C2a_G6-2','H1C1b_F10-1'] and 'Pan troglodytes' in species and 'Homo sapiens' in species
 engineered=line in ['NCRM5_FOSHu1','NCRM5_FOSHu2','NCRM5_FOSCh1','NCRM5_FOSCh2'] and species==['Homo sapiens']
 if not (pure or hybrid or engineered):continue
 fac=attr(k,'target');cond=attr(k,'kcl treatment')
 if fac not in ['IgG','FOS']:continue
 urls=[u.replace('ftp:','https:') for u in re.findall(r'^!Sample_supplementary_file_\d+ = (.*)',k,re.M) if ('_Human_piN_' in u or engineered and '_NCRM5_' in u) and u.endswith('.bw')]
 assert len(urls)==1,(gsm,urls)
 material='human' if pure else 'hybrid_human_allele' if hybrid else 'NCRM5_'+line.split('_')[1][:-1]
 rows.append(dict(gsm=gsm,line=line,factor=fac,state=cond,rep=attr(k,'batch'),material=material,url=urls[0]))
m=pd.DataFrame(rows);m.to_csv(out/'sample_manifest.tsv',sep='\t',index=False)
assert len(m[m.material=='human'])==16 and m[m.material=='human'].groupby(['line','factor','state']).size().eq(2).all()
# An assay-positive benchmark is chosen from author consensus peaks by number of contributing peak calls.
peaks=pd.read_csv(out/'consensus_FOS.bed.gz',sep='\t',header=None,names=['chrom','start','end','name','calls'])
peaks['calls_num']=peaks.calls.str.count(',')+1
ref=peaks[(peaks.chrom=='chr16')&((peaks.start-30015000).abs()>500000)&(peaks.end-peaks.start<=2000)].sort_values(['calls_num','start'],ascending=[False,True]).iloc[0]
pd.DataFrame([ref]).to_csv(out/'technical_control.tsv',sep='\t',index=False)
def job(r):
 dest=cache/(r.gsm+'.tsv.gz')
 extra=cache/(r.gsm+'_ITL5.tsv.gz')
 if dest.exists() and extra.exists():return
 with prev.RangeFile(r.url) as h:
  bw=prev.big.open(h)
  assert bw.chroms('chr16')==90338345
  rows=[]
  for reg,l,u in ([] if dest.exists() else [('locus',29890000,30125000),('technical',int(ref.start),int(ref.end))]):
   rows+= [(reg,a,b,c) for a,b,c in bw.records('chr16',l,u)]
  if not extra.exists():
   erows=[('ITL5_distal',a,b,c) for a,b,c in bw.records('chr16',30414500,30420000)]
   pd.DataFrame(erows,columns=['region','start','end','signal']).to_csv(extra,index=False,sep='\t',compression='gzip')
  bw.close()
 if dest.exists():return
 df=pd.DataFrame(rows,columns=['region','start','end','signal']);tmp=dest.with_suffix('.part');df.to_csv(tmp,sep='\t',index=False,compression='gzip');tmp.replace(dest)
 print(r.gsm,len(df),flush=True)
with concurrent.futures.ThreadPoolExecutor(8) as pool:
 list(pool.map(job,m.itertuples()))
