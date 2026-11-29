"""Human GRCh38. Intersect author BEDs with UCSC reviewed DOC2A promoters and a separately supplied FOS consensus interval."""
from pathlib import Path
import os
import csv,json,hashlib
from datetime import datetime,timezone
root=Path(os.environ["CLOCK_DATA_ROOT"]).expanduser().resolve() / "figure4" / "human"
src=root/'source'
def tsv(name,fields,rows):
 with (root/(name+'.tsv')).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n',extrasaction='ignore')
  w.writeheader();w.writerows(rows)
def overlap(a,b,c,d):
 return max(0,min(b,d)-max(a,c))
def span(t,a,b):
 return overlap(t-2000,t+2001,a,b)
genes=json.loads((src/'ncbiRefSeq.json').read_text())['ncbiRefSeq']
TSS=[dict(gene=g['name2'],accession=g['name'],strand=g['strand'],start=g['txStart'],end=g['txEnd'],tss=g['txStart'] if g['strand']=='+' else g['txEnd']-1,reviewed=int(g['name'].startswith(('NM_','NR_')))) for g in genes]
doc=[r for r in TSS if r['gene']=='DOC2A']
tsv('doc2a_refseq',['gene','accession','strand','start','end','tss','reviewed'],doc)
tss=sorted({r['tss'] for r in doc if r['reviewed']})
assert len(tss)==4 and len(doc)>4
tracklo=min(tss)-50000;trackhi=max(tss)+50001
u0,u1=30019026,30019891
ccres=[];links=[];nearby=[];fospairs=[];meta=[];byid=[]
for ct in ['ITL4','ITL5']:
 peaks=src/(ct+'.bed');lfile=src/(ct+'.pos.stat.txt')
 parsed=csv.reader(peaks.open(),delimiter='\t')
 n=0;fosids=set()
 for row in parsed:
  chrom,s,e,ccid=row[:4];a,b=int(s),int(e)
  assert a<b
  n+=1
  if chrom!='chr16' or not overlap(a,b,tracklo,trackhi):continue
  hits=sorted({r['tss'] for r in doc if r['reviewed'] and span(r['tss'],a,b)})
  fosover=overlap(a,b,u0,u1)
  ccres.append(dict(cell_type=ct,chrom=chrom,start=a,end=b,ccre_id=ccid,author_score=row[4],reviewed_promoter_tss=','.join(map(str,hits)),fos_consensus_overlap_bp=fosover))
  if fosover:fosids.add(ccid)
 ng=0; ndoc=0
 for row in csv.DictReader(lfile.open(),delimiter='\t'):
  gene,ccid=row['posPair'].split('|');ng+=1
  proxchr,distchr=row['chr_proximal'],row['chr_distal']
  a,b=int(row['start_distal']),int(row['end_distal'])
  if gene=='DOC2A':assert proxchr==distchr=='chr16'
  rd=dict(cell_type=ct,gene=gene,ccre_id=ccid,chrom=distchr,start=a,end=b,prox_chrom=proxchr,prox_start=row['start_proximal'],prox_end=row['end_proximal'],coacc=row['coacc'],corr=row['corr'],pval=row['pval'],fos_consensus_overlap_bp=overlap(a,b,u0,u1) if distchr=='chr16' else 0)
  if gene=='DOC2A':links.append(rd);ndoc+=1
  if distchr=='chr16' and overlap(a,b,tracklo,trackhi):nearby.append(rd)
  if rd['fos_consensus_overlap_bp'] or ccid in fosids:fospairs.append(rd)
 meta.append(dict(cell_type=ct,genomewide_ccres=n,genomewide_positive_pairs=ng,doc2a_pairs=ndoc,local_ccres=sum(1 for r in ccres if r['cell_type']==ct),ccres_in_curated_promoter=sum(1 for r in ccres if r['cell_type']==ct and r['reviewed_promoter_tss']),fos_region_ccres=','.join(sorted(fosids))))
fs=['cell_type','gene','ccre_id','chrom','start','end','prox_chrom','prox_start','prox_end','coacc','corr','pval','fos_consensus_overlap_bp']
tsv('local_ccres',['cell_type','chrom','start','end','ccre_id','author_score','reviewed_promoter_tss','fos_consensus_overlap_bp'],ccres)
tsv('doc2a_links',fs,links)
tsv('all_targets_of_local_elements',fs,nearby)
tsv('fos_interval_links',fs,fospairs)
tsv('counts',meta[0],meta)
for r in links:
 for side in ['proximal','distal']:
  a,b=(int(r['prox_start']),int(r['prox_end'])) if side=='proximal' else (int(r['start']),int(r['end']))
  for g in TSS:
   if side=='proximal' and min(abs(g['tss']-a),abs(g['tss']-b))<3000:
    byid.append(dict(cell_type=r['cell_type'],ccre_id=r['ccre_id'],anchor_start=a,anchor_end=b,**g))
tsv('proximal_anchor_tss_context',['cell_type','ccre_id','anchor_start','anchor_end','gene','accession','tss','strand','reviewed'],byid)
neighbors=[]
for ct in ['ITL4','ITL5']:
 selected=[r for r in ccres if r['cell_type']==ct]
 for r in selected:
  distance=max(u0-r['end'],r['start']-u1,0)
  if distance==min(max(u0-s['end'],s['start']-u1,0) for s in selected):
   pairs=[v['gene'] for v in nearby if v['cell_type']==ct and v['ccre_id']==r['ccre_id']]
   neighbors.append(dict(cell_type=ct,ccre_id=r['ccre_id'],start=r['start'],end=r['end'],gap_bp=distance,linked_genes=';'.join(sorted(set(pairs)))))
tsv('nearest_element_to_FOS',['cell_type','ccre_id','start','end','gap_bp','linked_genes'],neighbors)
urls=json.loads((src/'urls.json').read_text())
tsv('sources',['filename','url','bytes','sha256'],[dict(filename=n,url=url,bytes=(src/n).stat().st_size,sha256=hashlib.sha256((src/n).read_bytes()).hexdigest()) for n,url in urls.items()])
print(json.dumps({'time_utc':datetime.now(timezone.utc).isoformat(),'counts':meta,'FOS_link_genes':[(r['cell_type'],r['ccre_id'],r['gene']) for r in fospairs],'doc2a_links':[(r['cell_type'],r['ccre_id'],r['start']) for r in links]}))
