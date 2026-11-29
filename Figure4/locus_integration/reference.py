"""Retrieve exact human locus sequence and RefSeq models from UCSC. BED coordinates."""
from pathlib import Path
import os
import requests, csv, json, gzip, time
from urllib.parse import urlencode
O=Path(os.environ["CLOCK_DATA_ROOT"]).expanduser().resolve() / "figure4"/'reference'
O.mkdir(parents=True, exist_ok=True)
def retrieve(url,out):
    if out.exists():return out.read_bytes()
    for attempt in range(3):
        try:
            r=requests.get(url,timeout=(12,65)); r.raise_for_status()
            data=r.content
            if not data:raise ValueError('empty response')
            out.write_bytes(data);return data
        except Exception:
            if attempt==2:raise
            time.sleep(1)
def save(file,fields,rows):
    with (O/file).open('w') as f:
        t=csv.DictWriter(f,fields,delimiter='\t',extrasaction='ignore');t.writeheader();t.writerows(rows)
base='https://api.genome.ucsc.edu/getData/'
query={'genome':'hg38','track':'ncbiRefSeqCurated','chrom':'chr16','start':29000000,'end':31000000}
url=base+'track?'+urlencode(query)
models=json.loads(retrieve(url,O/'refseq_region.json'))[query['track']]
doc=[r for r in models if r['name2']=='DOC2A' and r['name'].startswith('NM_')]
assert doc and len(set(r['strand'] for r in doc))==1
tss=lambda r:r['txStart'] if r['strand']=='+' else r['txEnd']-1
save('DOC2A_transcripts.tsv',['name','chrom','strand','txStart','txEnd','tss0'],[dict(r,tss0=tss(r)) for r in doc])
center=tss(sorted(doc,key=lambda r:r['name'])[0])
print('models',[(r['name'],tss(r)) for r in doc],'anchor',center,flush=True)
start=center-500000;end=center+500001
sq=base+'sequence?'+urlencode({'genome':'hg38','chrom':'chr16','start':start,'end':end})
dna=json.loads(retrieve(sq,O/'sequence_region.json'))['dna'].upper()
assert len(dna)==end-start
(O/'hg38_chr16.fa').write_text('>chr16:'+str(start)+'-'+str(end)+' BED0\n'+dna+'\n')
save('neighbor_transcripts.tsv',['name','name2','strand','txStart','txEnd','tss0'],[dict(r,tss0=tss(r)) for r in models if r['txStart']<end and r['txEnd']>start])
(O/'sources.json').write_text(json.dumps({'annotation':url,'DNA':sq,'start0':start,'end0':end,'anchor_base0':center},indent=2))
