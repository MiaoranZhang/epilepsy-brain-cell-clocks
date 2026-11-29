"""Cache wider chr7 ChIP-Atlas peak records for the reverse projection of human linked elements."""
from pathlib import Path
import os
import csv,gzip,requests,concurrent.futures as cf
out=Path(os.environ["CLOCK_DATA_ROOT"]).expanduser().resolve() / "figure4" / "mouse"
rows=[r for r in csv.DictReader((out/'extended_sources.tsv').open(),delimiter='\t') if r['kind']=='bed']
def fetch(r):
    url=r['url']
    for attempt in range(5):
        try:
            response=requests.get(url,timeout=(12,45));response.raise_for_status()
            break
        except requests.RequestException:
            if attempt==4:raise
    peaks=[]
    for line in response.content.splitlines():
        f=line.split(b'\t')
        if len(f)>=5 and f[0]==b'chr7' and int(f[1])<135991067 and int(f[2])>131991066:
            peaks.append([r['gsm'],f[0].decode(),int(f[1]),int(f[2])])
    return peaks
with gzip.open(out/'atlas_wider_peaks.part','wt',newline='') as h:
    w=csv.writer(h,delimiter='\t');w.writerow(['gsm','chrom','start','end'])
    with cf.ThreadPoolExecutor(max_workers=4) as pool:
        for rows in pool.map(fetch,rows):w.writerows(rows)
(out/'atlas_wider_peaks.part').replace(out/'atlas_wider_peaks.tsv.gz')
