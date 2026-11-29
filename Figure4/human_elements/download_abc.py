from pathlib import Path
import os
import tempfile,urllib.request,concurrent.futures,hashlib,time
src='https://zenodo.org/api/records/18452572/files/Table_S3-1_broad_abc_celltypefilter.csv/content'
N=275610289; expected='3f287e1be24beef1aa010493fb4522b0'
root=Path(os.environ["CLOCK_DATA_ROOT"]).expanduser().resolve() / "figure4" / "human"/'source';cache=Path(tempfile.gettempdir())/'doc2a_18452572_ABC';cache.mkdir(exist_ok=True)
root.mkdir(parents=True, exist_ok=True)
bounds=[(start,min(N,start+4000000)) for start in range(0,N,4000000)]
def download(b):
 l,r=b;f=cache/str(l)
 if f.exists() and f.stat().st_size==r-l:return f
 for i in range(3):
  try:
   req=urllib.request.Request(src+f'?range={l}',headers={'Range':f'bytes={l}-{r-1}'})
   with urllib.request.urlopen(req,timeout=40) as z:
    assert z.status==206 and z.headers['Content-Range']==f'bytes {l}-{r-1}/{N}'
    b=z.read();assert len(b)==r-l
   f.write_bytes(b);return f
  except Exception as e:
   if i==2:raise
   time.sleep(2+i*2)
with concurrent.futures.ThreadPoolExecutor(7) as ex:
 for i,f in enumerate(ex.map(download,bounds)):
  if i%10==0:print(i,flush=True)
out=root/'Table_S3-1_broad_abc_celltypefilter.csv'
h=hashlib.md5()
with out.open('wb') as dest:
 for l,r in bounds:
  b=(cache/str(l)).read_bytes();h.update(b);dest.write(b)
assert h.hexdigest()==expected
print(expected,flush=True)
