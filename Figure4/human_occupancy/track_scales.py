"""Read the original global header stats from bigWig. sumData is the integral over bases."""
from pathlib import Path
import os
import requests,struct,concurrent.futures
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
import pandas as pd
out=Path(os.environ["CLOCK_DATA_ROOT"]).expanduser().resolve() / "figure4" / "occupancy"
manifest=pd.read_csv(out/'sample_manifest.tsv',sep='\t')
def grab(u,a,b):
 session=requests.Session()
 session.mount('https://',HTTPAdapter(max_retries=Retry(total=4,backoff_factor=0.6,status_forcelist=[429,500,502,503,504])))
 with session:r=session.get(u,headers={'Range':f'bytes={a}-{b}','Accept-Encoding':'identity'},timeout=(12,45))
 r.raise_for_status()
 assert r.status_code==206 and r.headers['Content-Range'].startswith(f'bytes {a}-{b}/')
 return r.content
def read(r):
 d=grab(r.url,0,65535);assert struct.unpack_from('<I',d,0)[0]==0x888FFC26
 at=struct.unpack_from('<Q',d,44)[0]
 if at+40>len(d): d=grab(r.url,at,at+39);at=0
 bases,mn,mx,total,total2=struct.unpack_from('<Qdddd',d,at);assert bases>0 and total>0
 return (r.gsm,bases,mn,mx,total)
old=out/'track_headers.tsv'
rows=list(pd.read_csv(old,sep='\t').itertuples(index=False,name=None)) if old.exists() else []
download=manifest[~manifest.gsm.isin([r[0] for r in rows])]
with concurrent.futures.ThreadPoolExecutor(8) as ex:rows.extend(ex.map(read,download.itertuples()))
pd.DataFrame(rows,columns=['gsm','bases_covered','min','max','sumData']).to_csv(out/'track_headers.tsv',sep='\t',index=False)
