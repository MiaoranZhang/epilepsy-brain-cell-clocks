"""Retrieve indexed ChIP-Atlas mm9 records and genome-wide peak lists; cache only the searched region."""
from pathlib import Path
import os
import sys,importlib.util,concurrent.futures as cf
out=Path(os.environ["CLOCK_DATA_ROOT"]).expanduser().resolve() / "figure4" / "mouse"
prior=Path(__file__).resolve().parents[1]/'mouse_promoter'
spec=importlib.util.spec_from_file_location('source_locus',prior/'locus.py')
lib=importlib.util.module_from_spec(spec);spec.loader.exec_module(lib)
lib.lo=133991066-100000;lib.hi=133991066+100001
lib.cache=out/'extended';lib.cache.mkdir(parents=True, exist_ok=True)
m=lib.manifest()
jobs=[j for j in lib.get_tasks(m) if j[1]!='geo']
import csv
with (out/'extended_sources.tsv').open('w',newline='',encoding='utf8') as h:
 w=csv.writer(h,delimiter='\t');w.writerow(['gsm','kind','url','assembly','chr','start','end'])
 for a,b,c in jobs:w.writerow([a,b,c,'mm9','chr7',lib.lo,lib.hi])
with cf.ThreadPoolExecutor(max_workers=10) as pool:
 futures={pool.submit(lib.extract,j):j for j in jobs}
 for f in cf.as_completed(futures):
  try:f.result()
  except Exception as e:raise RuntimeError(f'Failed to retrieve {futures[f][:2]}') from e
print('cached',len(list(lib.cache.glob('*.tsv.gz'))),'of',len(jobs),flush=True)
