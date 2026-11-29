from pathlib import Path
import os
from collections import Counter
from datetime import datetime,timezone
import hashlib,csv,gzip,json
base=Path(os.environ["CLOCK_DATA_ROOT"]).expanduser().resolve() / "figure4" / "human"
src=base/'source'/'Table_S3-1_broad_abc_celltypefilter.csv'
if not src.exists():
 src=src.with_suffix('.csv.gz')
open_abc=gzip.open if src.suffix=='.gz' else open
h=hashlib.md5()
with open_abc(src,'rb') as f:
 for block in iter(lambda:f.read(8*1024*1024),b''):h.update(block)
assert h.hexdigest()=='3f287e1be24beef1aa010493fb4522b0'
sets={name:[] for name in ('doc2a','fos_peak','itL4_Li_element','itL5_Li_element','proximal_Li_anchor','nearest_Li_element')}
win={'fos_peak':(30019026,30019891),'itL4_Li_element':(29894282,29894781),'itL5_Li_element':(30416831,30417330),'proximal_Li_anchor':(30021456,30021955),'nearest_Li_element':(30018453,30018952)}
fields=['CellType','chr','start','end','class','TargetGene','TargetGeneEnsembl_ID','TargetGeneTSS','ABC.Score','normalized_atac_enh','normalized_h3k27ac_enh','hic_contact','isSelfPromoter','range']
num=Counter()
for n,coords in [('NCRM5_FOS',(30018603,30019104))]:
 win[n]=coords;sets[n]=[]
with open_abc(src,'rt') as f:
 for r in csv.DictReader(f):
  num[r['CellType']]+=1
  if r['chr']!='chr16':continue
  if r['TargetGene']=='DOC2A' or r['TargetGeneEnsembl_ID']=='ENSG00000149927':
   assert r['TargetGene']=='DOC2A' and r['TargetGeneEnsembl_ID']=='ENSG00000149927'
   sets['doc2a'].append(r)
  a,b=int(r['start']),int(r['end'])
  for name,(l,u) in win.items():
   if a<u and b>l:sets[name].append(r)
for name,rows in sets.items():
 with (base/('ABC_'+name+'.tsv')).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore',delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
out={'time_utc':datetime.now(timezone.utc).isoformat(),'doi':'10.5281/zenodo.18452572','file':'Table_S3-1_broad_abc_celltypefilter.csv','md5':h.hexdigest(),'rows_by_celltype':dict(num),'hits':{k:len(v) for k,v in sets.items()},'FOS_region_targets':sorted(set(r['TargetGene'] for r in sets['fos_peak']))}
(base/'ABC_summary.json').write_text(json.dumps(out,indent=2))
out.update({'journal_tables_doi':'10.5281/zenodo.20386338','publication':'10.1016/j.cell.2026.08.012','genome':'GRCh38'})
(base/'ABC_summary.json').write_text(json.dumps(out,indent=2))
print(json.dumps(out))
