"""Extract exact UCSC chain blocks over the regional search space; no added mapping quality threshold."""
import csv, gzip, hashlib, io, requests, concurrent.futures as cf, tempfile, time
from pathlib import Path
import os
p=Path(os.environ["CLOCK_DATA_ROOT"]).expanduser().resolve() / "figure4" / "mouse"/'chain';p.mkdir(parents=True, exist_ok=True)
jobs=[('mm9','Hg19','chr7',133391066,134591067),('hg19','Hg38','chr16',28000000,33000000),('hg38','Hg19','chr16',28000000,33000000),('hg19','Mm9','chr16',28000000,33000000)]
def download(url):
    for attempt in range(6):
        try:
            first=requests.get(url,headers={'Range':'bytes=0-0'},timeout=15);first.raise_for_status();break
        except requests.RequestException:
            if attempt==5:raise
            time.sleep(1)
    first.raise_for_status()
    assert first.status_code==206
    n=int(first.headers['Content-Range'].split('/')[-1])
    step=1024*1024
    def part(i):
        end=min(n,i+step)-1
        disk=Path(tempfile.gettempdir())/'doc2a_chain_chunks'/url.split('/')[-1]/str(i)
        disk.parent.mkdir(parents=True,exist_ok=True)
        if disk.exists() and disk.stat().st_size==end-i+1:return disk.read_bytes()
        for attempt in range(7):
            try:
                r=requests.get(url,headers={'Range':f'bytes={i}-{end}','Accept-Encoding':'identity'},timeout=35)
                assert r.status_code==206 and r.headers['Content-Range']==f'bytes {i}-{end}/{n}' and len(r.content)==end-i+1
                disk.write_bytes(r.content);return r.content
            except Exception:
                if attempt==6:raise
                time.sleep(1)
    with cf.ThreadPoolExecutor(max_workers=12) as pool:
        return b''.join(pool.map(part,range(0,n,step)))
def main(j):
    source,dest,chrom,lo,hi=j
    tag=source+'To'+dest
    url='https://genome-browser.s3.amazonaws.com/goldenPath/'+source+'/liftOver/'+tag+'.over.chain.gz'
    rawdata=download(url)
    digest=hashlib.sha256(rawdata).hexdigest()
    rows=[];wanted=False
    with gzip.GzipFile(fileobj=io.BytesIO(rawdata)) as f:
        for raw in f:
            if raw.startswith(b'chain '):
                _,score,t,tsize,tstr,ts,te,q,qsize,qs,qp,qe,chainid=raw.split()
                wanted=(t==chrom.encode() and int(te)>lo and int(ts)<hi)
                if wanted:
                    assert tstr==b'+'
                    tx,qx,qn=int(ts),int(qp),int(qsize)
            elif wanted and raw.strip():
                nums=list(map(int,raw.split()));size=nums[0]
                if tx<hi and tx+size>lo:
                    start=qx if qs==b'+' else qn-(qx+size)
                    rows.append((t.decode(),tx,tx+size,q.decode(),start,start+size,qs.decode(),chainid.decode(),score.decode()))
                if len(nums)==3:tx+=size+nums[1];qx+=size+nums[2]
    with gzip.open(p/(tag+'.tsv.gz'),'wt',newline='') as h:
        w=csv.writer(h,delimiter='\t');w.writerow(['src_chr','start','end','dest_chr','dest_start','dest_end','strand','chain_id','score']);w.writerows(rows)
    return (tag,url,digest,len(rawdata),len(rows),chrom,lo,hi)
with (p/'sources.tsv').open('w',newline='') as h:
    w=csv.writer(h,delimiter='\t');w.writerow(['direction','URL','SHA256','bytes','retained_blocks','chr','start','end'])
    for v in cf.ThreadPoolExecutor(max_workers=4).map(main,jobs):w.writerow(v);print(v[0],v[4],flush=True)
