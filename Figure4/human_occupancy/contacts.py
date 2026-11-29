"""Intersect the author significant WashU contact midpoints with a priori RefSeq DOC2A promoter windows; lift both endpoints."""
from pathlib import Path
import os
import csv,gzip,bisect
out=Path(os.environ["CLOCK_DATA_ROOT"]).expanduser().resolve() / "figure4" / "occupancy"
blocks=[]
with gzip.open(out/'hg19ToHg38.over.chain.gz','rt') as f:
    keep=False
    for l in f:
        s=l.split()
        if not s:continue
        if s[0]=='chain':
            keep=s[2]=='chr16' and s[7]=='chr16' and s[4]=='+' and s[9]=='+'
            a,b=int(s[5]),int(s[10]);cid=s[-1];continue
        if keep:blocks.append((a,a+int(s[0]),b,cid))
        a+=int(s[0]);b+=int(s[0])
        if len(s)==3:a+=int(s[1]);b+=int(s[2])
def lift(x):
    ans=[(o+x-a,c) for a,b,o,c in blocks if a<=x<b];assert len(ans)==1;return ans[0][0]
prom19=(30022347-2000,30024916+2001)
assert [lift(x) for x in [30022347,30022742,30023649,30024916]]==[30011026,30011421,30012328,30013595]
results=[];k=0
with gzip.open(out/'GSM3106832_cortical.cutoff.5.washU.txt.gz','rt') as f:
    for line in f:
        a,b,score=line.strip().split('\t');k+=1
        d=[s.split(',') for s in [a,b]]
        for i,(c,x,e) in enumerate(d):
            if c!='chr16' or not prom19[0]<=int(x)<prom19[1]:continue
            c2,y,_=d[1-i]
            if c2!='chr16':raise ValueError('trans conversion needed')
            results.append((c,int(x),int(y),lift(int(x)),lift(int(y)),score))
with open(out/'iN_promoter_contacts.tsv','w',newline='') as f:
    w=csv.writer(f,delimiter='\t');w.writerow(['chr','hg19_promoter_midpoint','hg19_other_midpoint','hg38_promoter_midpoint','hg38_other_midpoint','author_CHiCAGO_score']);w.writerows(results)
print('author significant WashU contacts genome-wide:',k,'contacts with at least one chr16 midpoint in DOC2A promoter union:',results)
