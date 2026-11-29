from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import os
import urllib.request,json
root=Path(os.environ["CLOCK_DATA_ROOT"]).expanduser().resolve() / "figure4" / "human"/'source'
root.mkdir(parents=True, exist_ok=True)
base='https://www.catlas.org/catlasv1/humanbrain/data/'
urls={f'{g}.bed':base+f'cCREs/{g}.bed' for g in ('ITL4','ITL5')}
urls.update({f'{g}.pos.stat.txt':base+f'conns/{g}.pos.stat.txt' for g in ('ITL4','ITL5')})
urls['ncbiRefSeq.json']='https://api.genome.ucsc.edu/getData/track?genome=hg38;track=ncbiRefSeq;chrom=chr16;start=30000000;end=30200000'
def get(pair):
 name,url=pair;p=root/name
 if not p.exists():
  with urllib.request.urlopen(url, timeout=90) as stream:
   content=stream.read()
  assert not content.startswith(b'<')
  p.write_bytes(content)
 print(name,p.stat().st_size,flush=True)
with ThreadPoolExecutor(5) as ex:list(ex.map(get,urls.items()))
(root/'urls.json').write_text(json.dumps(urls,indent=2))
