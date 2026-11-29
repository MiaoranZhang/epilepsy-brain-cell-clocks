"""Nott 2019 NeuN primary cortex: TSS-anchored 5-kb PLAC-seq contacts and histone peaks.
Parse UCSC chains to preserve exact aligned blocks; emit both builds and aligned bp.
"""
from pathlib import Path
import os
import requests,gzip,csv,json,hashlib,re
from urllib.parse import urlencode
O=Path(os.environ["CLOCK_DATA_ROOT"]).expanduser().resolve() / "figure4"/'cortex';O.mkdir(parents=True, exist_ok=True);raw=O/'raw';raw.mkdir(exist_ok=True)
urls={}
def fetch(url,name):
 urls[name]=url;p=raw/name
 if not p.exists():
  r=requests.get(url,timeout=(15,120));r.raise_for_status();p.write_bytes(r.content)
 return p
base='https://raw.githubusercontent.com/nottalexi/brain-cell-type-peak-files/master/'
bed=fetch(base+'PLACseq/NeuN.5k.2.peaks.bedpe','PLAC.bedpe')
chain=fetch('https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz','hg19ToHg38.over.chain.gz')
base19='https://api.genome.ucsc.edu/getData/track?'+urlencode(dict(genome='hg19',track='ncbiRefSeqCurated',chrom='chr16',start=28800000,end=31200000))
models=json.loads(fetch(base19,'ref_hg19.json').read_bytes())['ncbiRefSeqCurated']
def tss(r):return r['txStart'] if r['strand']=='+' else r['txEnd']-1
ts=sorted({tss(r) for r in models if r['name2']=='DOC2A' and r['name'].startswith('NM_')})
assert ts
chains=[]
with gzip.open(chain,'rt') as f:
 for line in f:
  row=line.split()
  if not row:continue
  if row[0]=='chain':
   keep=row[2]=='chr16' and int(row[6])>ts[0]-2000000 and int(row[5])<ts[-1]+2000000
   if keep:
    score,chrom,qsize,strand,ident=int(row[1]),row[7],int(row[8]),row[9],row[12]
    tp,qp=int(row[5]),int(row[10]);blocks=[];chains.append((score,chrom,qsize,strand,ident,blocks))
  elif keep:
   k=int(row[0]);blocks.append((tp,tp+k,qp));tp+=k;qp+=k
   if len(row)==3:tp+=int(row[1]);qp+=int(row[2])
def map19(a,b):
 options=[]
 for score,chrom,size,strand,ident,blocks in chains:
  out=[]
  for u,v,q in blocks:
   l=max(a,u);r=min(b,v)
   if l>=r:continue
   left,right=q+l-u,q+r-u
   out.append((left,right) if strand=='+' else (size-right,size-left))
  if out:
   options.append((sum(r-l for l,r in out),score,chrom,min(l for l,_ in out),max(r for _,r in out),ident,strand,','.join('%d-%d'%s for s in sorted(out))))
 if not options:return ('',None,None,0,'','','',0)
 bp,score,chr_,l,r,id_,strand,blocks=max(options)
 return (chr_,l,r,bp,id_,strand,blocks,len(options))
def write(name,rows,fields):
 with (O/name).open('w') as f:
  w=csv.DictWriter(f,fields,delimiter='\t',extrasaction='ignore');w.writeheader();w.writerows(rows)
def projected(a,b):
 c,l,r,bp,id_,st,blocks,n=map19(a,b)
 return dict(chr38=c,start38=l,end38=r,mapped_bp=bp,chain=id_,mapping_strand=st,aligned_blocks38=blocks,mapping_candidates=n)
def names(a,b):
 return ','.join(sorted({r['name2'] for r in models if a<=tss(r)<b and r['name'].startswith('NM_')}))
cols=list(projected(ts[0],ts[0]+1))
rows=[]
for line in bed.open():
 v=line.strip().split()
 if len(v)<6 or v[0]!='chr16' or v[3]!='chr16':continue
 a,b,c,d=map(int,[v[1],v[2],v[4],v[5]])
 for u,h,l,r in [(a,b,c,d),(c,d,a,b)]:
  if any(u<=t<h for t in ts):
   rows.append(dict(anchor19=u,anchor_end19=h,anchor_TSS_genes=names(u,h),anchor_start38=map19(u,h)[1],anchor_end38=map19(u,h)[2],partner19=l,partner_end19=r,partner_TSS_genes=names(l,r),author_extra='|'.join(v[6:]),**projected(l,r)))
write('DOC2A_neuron_contacts.tsv',rows,['anchor19','anchor_end19','anchor_start38','anchor_end38','anchor_TSS_genes','partner19','partner_end19','partner_TSS_genes','author_extra']+cols)
peaks=[]
for typ,name in [('ATAC','NeuN_optimal_peak_IDR_ENCODE.ATAC.bed'),('H3K27ac','NeuN_optimal_peak.H3K27.bed'),('H3K4me3','NeuN_optimal_peak.H3K4me3.bed')]:
 f=fetch(base+typ+'/'+name,name)
 for line in f.open():
  v=line.rstrip().split()
  if v[0]!='chr16':continue
  l,r=int(v[1]),int(v[2])
  if l>ts[-1]+120000 or r<ts[0]-120000:continue
  peaks.append(dict(assay=typ,start19=l,end19=r,**projected(l,r)))
write('NeuN_peaks.tsv',peaks,['assay','start19','end19']+cols)
write('tss_crosscheck.tsv',[dict(start19=t,**projected(t,t+1)) for t in ts],['start19']+cols)
(O/'sources.json').write_text(json.dumps({name:{'url':url,'sha256':hashlib.sha256((raw/name).read_bytes()).hexdigest()} for name,url in urls.items()},indent=2))
print('TSS',ts,'TSS-anchored contacts',len(rows),'distinct partners',len(set(r['partner19'] for r in rows)),'peaks',len(peaks))
print('contacts',[(r['anchor_TSS_genes'],r['start38'],r['end38'],r['partner_TSS_genes']) for r in rows])
