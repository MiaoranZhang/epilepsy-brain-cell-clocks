"""Fetch inference files from the authors' repository at a single git revision."""
import concurrent.futures
import hashlib
import json
import os
from pathlib import Path
import urllib.request
import time

ROOT = Path(os.environ['CLOCK_DATA_ROOT']) / 'brain_clock_benchmark_20261121' / 'models/scageclock'
ROOT.mkdir(parents=True, exist_ok=True)
revision = 'd4ce49daa85b959b537053f35e811017373ec096'
if not (ROOT/'tree.json').exists():
    url = f'https://api.github.com/repos/gangcai/scageclock/git/trees/{revision}?recursive=1'
    with urllib.request.urlopen(url,timeout=90) as response:
        (ROOT/'tree.json').write_bytes(response.read())
tree = json.loads((ROOT/'tree.json').read_text())
commit = revision
def download(entry):
    name = entry['path']
    p = ROOT / name
    p.parent.mkdir(parents=True, exist_ok=True)
    for attempt in range(5):
        try:
            if not p.exists() or p.stat().st_size != entry['size']:
                url = f"https://raw.githubusercontent.com/gangcai/scageclock/{commit}/{name}"
                with urllib.request.urlopen(url, timeout=120) as response:
                    p.write_bytes(response.read())
            data = p.read_bytes()
            assert hashlib.sha1(f"blob {len(data)}\0".encode()+data).hexdigest()==entry['sha'], name
            return (name, hashlib.sha256(data).hexdigest())
        except Exception:
            if attempt == 4: raise
            time.sleep(attempt+1)
fixed={'data/metadata/h5ad_var.tsv','scageclock/utility.py','scageclock/scAgeClock.py',
       'scageclock/evaluation.py','scageclock/formatting.py','scageclock/model/GatedMultiheadAttention.py'}
files=[e for e in tree['tree'] if e['type']=='blob' and (e['path'] in fixed or
       e['path'].startswith(('data/trained_models/','data/metadata/categorical_features_index/')))]
with concurrent.futures.ThreadPoolExecutor(6) as pool: 
    out = dict(pool.map(download, files))
(ROOT/'sha256.json').write_text(json.dumps({'git_commit':commit,'files':out}, indent=2))
print(commit, len(files), flush=True)
