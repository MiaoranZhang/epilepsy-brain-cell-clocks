"""Recompute matched FOS and IgG on the exact NCRM5 x L5 IT intersection."""
from pathlib import Path
import os
import csv,gzip,statistics,collections
o=Path(os.environ["CLOCK_DATA_ROOT"]).expanduser().resolve() / "figure4";s=o/'occupancy'
def rows(f):
 with (gzip.open if f.suffix=='.gz' else open)(f,'rt') as h:return list(csv.DictReader(h,delimiter='\t'))
def write(path,rs):
 with (o/path).open('w') as f:
  w=csv.DictWriter(f,rs[0],delimiter='\t');w.writeheader();w.writerows(rs)
abc=rows(o/'human/ABC_NCRM5_FOS.tsv')
v=next(r for r in abc if r['CellType']=='L5IT' and r['TargetGene']=='DOC2A')
pk=next(r for r in rows(s/'peak_overlap.tsv') if r['dataset']=='NCRM5' and r['region']=='DOC2A_near_FOS_consensus')
l=max(int(v['start']),int(pk['nearest_start']));r=min(int(v['end']),int(pk['nearest_end']));assert r-l==349
m=rows(s/'sample_manifest.tsv');hs={t['gsm']:float(t['sumData']) for t in rows(s/'track_headers.tsv')}
matched=[t for t in rows(s/'matched_FOS_IgG.tsv') if t['window']=='NCRM5_peak'];vals={}
for t in m:
 gsm=t['gsm'];f=s/'cache'/(gsm+'.tsv.gz')
 vals[gsm]=sum(max(0,min(r,int(d['end']))-max(l,int(d['start'])))*float(d['signal']) for d in rows(f) if d['region']=='locus')/(r-l)*1e9/hs[gsm]
out=[]
for t in matched:
 a,b=vals[t['FOS_GSM']],vals[t['IgG_GSM']]
 out.append(dict(material=t['material'],line=t['line'],state=t['state'],rep=t['rep'],FOS_GSM=t['FOS_GSM'],IgG_GSM=t['IgG_GSM'],start=l,end=r,FOS=a,IgG=b,difference=a-b))
write('shared349_pairs.tsv',out);allstats=[]
for group in sorted(set((t['material'],t['state']) for t in out)):
 v=[t for t in out if (t['material'],t['state'])==group];f=sum(t['FOS'] for t in v);g=sum(t['IgG'] for t in v)
 allstats.append(dict(material=group[0],state=group[1],pairs=len(v),above=sum(t['difference']>0 for t in v),ties=sum(t['difference']==0 for t in v),mean_FOS=f/len(v),mean_IgG=g/len(v),ratio_of_means=f/g if g else '',median_difference=statistics.median(t['difference'] for t in v)))
write('shared349_summary.tsv',allstats)
print([(v['material'],v['above'],v['pairs'],v['ratio_of_means']) for v in allstats if v['state']=='2hrKCl'])
