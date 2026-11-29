"""Independent-locus positive control chosen solely from the four author-supplied ChIP peak lists."""
from pathlib import Path
import concurrent.futures as cf
import pandas as pd
import locus as L
datasets=["GSM1467425","GSM1467434","GSM1467427","GSM1467436"]
peaks=[]
for gsm in datasets:
    frame=pd.read_csv(next(L.source.glob(gsm+"*peaks*")),sep="\t",header=None)
    peaks.append(frame[frame[0]==L.chrom])
hits=[]
for _,row in peaks[0].iterrows():
    starts=[row[1]];ends=[row[2]];scores=[row[4]]
    for frame in peaks[1:]:
        sub=frame[(frame[1]<row[2]) & (frame[2]>row[1])]
        if len(sub)!=1:break
        other=sub.iloc[0];starts.append(other[1]);ends.append(other[2]);scores.append(other[4])
    if len(scores)==4 and max(starts)<min(ends):hits.append((min(scores),int(max(starts)),int(min(ends))))
score,L.lo,L.hi=max(hits)
pd.DataFrame([dict(chrom=L.chrom,start=L.lo,end=L.hi,min_author_peak_score=score,consensus_candidates=len(hits),source_gsm=",".join(datasets))]).to_csv(L.out/"positive_control.tsv",sep="\t",index=False)
L.cache=L.out/"control_cache";L.cache.mkdir(exist_ok=True)
m=L.manifest()
chosen=m[m.gsm.isin(datasets)]
select=set(datasets)|set(chosen.matched_input)
tasks=[x for x in L.get_tasks(m) if x[0] in select and x[1]=="atlas"]
with cf.ThreadPoolExecutor(6) as ex:list(ex.map(L.extract,tasks))
print("Control intervals:",len(tasks),L.lo,L.hi)
