"""Re-read full-resolution mm9 coverage at Doc2a; predeclared windows and matched inputs."""
from pathlib import Path
import os
import concurrent.futures as cf
import gzip,io,re,sys
import requests
import numpy as np
import pandas as pd
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

out=Path(os.environ["CLOCK_DATA_ROOT"]).expanduser().resolve() / "figure4" / "mouse_promoter"
source=out.parent/"mouse_perturbation"/"public"
cache=out/"locus_cache"
cache.mkdir(parents=True, exist_ok=True)
import pybigtools as big
# A single region covers both annotated TSS, the gene body and the downstream adjacent promoters.
lo,hi=133982000,134015000
starts=[133991066,133991230]
end=133996219
chrom="chr7"
def get_session():
    s=requests.Session()
    s.mount("https://",HTTPAdapter(max_retries=Retry(total=2,backoff_factor=.25,status_forcelist=[429,500,502,503,504])))
    return s

class RangeFile(io.RawIOBase):
    def __init__(self,url):
        self.url=url
        self.session=get_session()
        self.pos=0;self.block=65536;self.pages={};self.length=None
        self._page(0)
    def _page(self,n):
        if n not in self.pages:
            a=n*self.block;b=a+self.block-1
            with self.session.get(self.url,headers={"Range":f"bytes={a}-{b}","Accept-Encoding":"identity"},stream=True,timeout=(10,30)) as r:
                if r.status_code!=206: raise OSError(f"Range status {r.status_code} for {self.url}")
                head=re.fullmatch(r"bytes (\d+)-(\d+)/(\d+)",r.headers["Content-Range"])
                if not head or int(head[1])!=a:raise OSError("Inconsistent byte offset")
                self.length=int(head[3]);self.pages[n]=r.content
                if len(self.pages[n])!=int(head[2])-a+1:raise OSError("Incomplete block")
        return self.pages[n]
    def seek(self,off,whence=0):
        self.pos=(0 if whence==0 else self.pos if whence==1 else self.length)+off
        if self.pos<0:raise ValueError("Negative seek")
        return self.pos
    def tell(self):return self.pos
    def readable(self):return True
    def seekable(self):return True
    def read(self,n=-1):
        n=self.length-self.pos if n<0 else min(n,self.length-self.pos)
        parts=[]
        while n>0:
            page=self._page(self.pos//self.block);i=self.pos%self.block;k=min(n,len(page)-i)
            if k<=0:raise OSError("Short read")
            parts.append(page[i:i+k]);n-=k;self.pos+=k
        return b"".join(parts)
    def readinto(self,b):
        d=self.read(len(b));b[:len(d)]=d;return len(d)
    def close(self):
        self.session.close()
        super().close()

def manifest():
    samples={};gsm=None
    with gzip.open(source/"GSE60192_family.soft.gz","rt") as h:
        for line in h:
            line=line.strip()
            if line.startswith("^SAMPLE = "):gsm=line.split()[-1];samples[gsm]={}
            if gsm is None:continue
            d=samples[gsm]
            if line.startswith("!Sample_title = "):d["title"]=line.split(" = ")[1]
            if line.startswith("!Sample_relation = SRA:"):d["srx"]=line.split("=")[-1]
            if line.startswith("!Sample_supplementary_file_1") and line.endswith(".bw"):d["geo_bw"]=line.split(" = ")[1].replace("ftp:","https:")
    rows=[]
    for gsm,d in samples.items():
        title=d.get("title","");batch=int(re.search(r"sample #(\d+)",title)[1])
        if batch<3:continue
        if "input" in title.lower():tf="input"
        elif "CFOS ChIP" in title:tf="FOS"
        elif "FOSB ChIP" in title:tf="FOSB"
        else:continue
        ab=re.search(r"(sc[0-9]+) antibody",title)
        state="stim" if "KCl" in title else "unstim"
        rn="control" if "control shRNA" in title else "Fos_KD" if "c-Fos shRNA" in title else "Fosb_KD" if "FosB shRNA" in title else "none"
        rows.append(dict(gsm=gsm,srx=d["srx"],batch=batch,factor=tf,antibody=ab[1] if ab else "",state=state,rna=rn,geo_bw=d.get("geo_bw","")))
    f=pd.DataFrame(rows)
    for i,r in f.iterrows():
        sel=f[(f.factor=="input") & (f.batch==r.batch)&(f.state==r.state)&(f.rna==r.rna)]
        if len(sel)!=1:raise ValueError(r.to_dict())
        f.loc[i,"matched_input"]=sel.iloc[0].gsm
    return f

def extract(task):
    gsm,kind,url=task
    file=cache/f"{gsm}_{kind}.tsv.gz"
    if file.exists():return
    if kind=="bed":
        sess=get_session()
        with sess.get(url,timeout=(12,35)) as resp:
            resp.raise_for_status();v=pd.read_csv(io.BytesIO(resp.content),sep="\t",header=None)
            if len(v.columns)<5:raise ValueError(f"Bad peaks {url}")
            total=len(v);v=v[(v[0]==chrom)&(v[1]<hi)&(v[2]>lo)].iloc[:,:5].copy()
            v.columns=["chrom","start","end","name","score"]
            v.attrs["total"]=total
        sess.close()
    else:
        with RangeFile(url) as handle:
            bw=big.open(handle)
            if bw.chroms(chrom)!=152524553: raise ValueError(f"Unexpected mm9 chr7 length: {bw.chroms(chrom)}")
            v=pd.DataFrame(list(bw.records(chrom,lo,hi)),columns=["start","end","value"])
            bw.close()
    tmp=file.with_name(file.name+".part")
    v.to_csv(tmp,sep="\t",index=False,compression="gzip");tmp.replace(file)

def get_tasks(f):
    jobs=[]
    for r in f.itertuples():
        base="https://chip-atlas.dbcls.jp/data/mm9/eachData"
        jobs.append((r.gsm,"atlas",f"{base}/bw/{r.srx}.bw"))
        if r.factor!="input":
            jobs.append((r.gsm,"bed",f"{base}/bed05/{r.srx}.05.bed"))
            jobs.append((r.gsm,"geo",r.geo_bw))
    return jobs
def main():
    m=manifest()
    m.to_csv(out/"track_manifest.tsv",sep="\t",index=False)
    tasks=get_tasks(m)
    if "pilot" in sys.argv:tasks=[x for x in tasks if x[0]=="GSM1467425"]
    errors=[]
    with cf.ThreadPoolExecutor(max_workers=8) as pool:
        futures={pool.submit(extract,x):x for x in tasks}
        for future in cf.as_completed(futures):
            x=futures[future]
            try:future.result()
            except Exception as e:errors.append((x,str(e)));print("error",x[:2],str(e)[:200],flush=True)
    print("Tracks completed",len(tasks)-len(errors),"of",len(tasks),flush=True)
    if errors:raise SystemExit(1)
if __name__=="__main__":main()
