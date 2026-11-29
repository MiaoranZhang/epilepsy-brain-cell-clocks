"""Intersect in hg38; require positive base overlap and retain zero-hit rows."""
from pathlib import Path
import os
import csv,gzip
from datetime import datetime,timezone
root=Path(os.environ["CLOCK_DATA_ROOT"]).expanduser().resolve() / "figure4"
def read(s):
 with (root/s).open() as f:return list(csv.DictReader(f,delimiter='\t'))
def dump(name,rows):
 with (root/name).open('w') as f:
  w=csv.DictWriter(f,rows[0],delimiter='\t');w.writeheader();w.writerows(rows)
links=read('human/doc2a_links.tsv');tokens=read('cortex/DOC2A_neuron_contacts.tsv')
T=sorted(int(r['tss0']) for r in read('reference/DOC2A_transcripts.tsv'))
def interval(l,r):return int(l),int(r)
def overlap(a,b):return max(0,min(a[1],b[1])-max(a[0],b[0]))
regions=[('NM_promoters',(min(T)-2000,max(T)+2001)),('proximal_anchor',interval(links[0]['prox_start'],links[0]['prox_end']))]
regions.extend((l['cell_type']+'_'+l['ccre_id'],interval(l['start'],l['end'])) for l in links)
regions.extend(('PLAC_partner_'+str(i+1),interval(t['start38'],t['end38'])) for i,t in enumerate(tokens))
near=read('human/nearest_element_to_FOS.tsv')[0]
regions.append(('nearest_accessible_'+near['ccre_id'],interval(near['start'],near['end'])))
abc=[r for r in read('human/ABC_doc2a.tsv') if r['CellType'] in ['L4IT','L5IT']]
regions.extend(('ABC_'+r['CellType']+'_'+r['start'],interval(r['start'],r['end'])) for r in abc)
allrows=[]
for catalog,fn in [('FOS_consensus','consensus_FOS.bed.gz'),('NCRM5_variant_comparison','GSE292529_NCRM5_FOSHuvsCh_Peaks.bed.gz')]:
 with gzip.open(root/'occupancy'/fn,'rt') as f:
  pk=[(int(r[1]),int(r[2])) for r in csv.reader(f,delimiter='\t') if r[0]=='chr16']
 for name,r in regions:
  hits=[(lo,hi,overlap(r,(lo,hi))) for lo,hi in pk if overlap(r,(lo,hi))]
  allrows.append(dict(region=name,chr='chr16',start=r[0],end=r[1],catalog=catalog,n_peaks=len(hits),overlaps='|'.join('%d-%d:%d'%x for x in hits)))
dump('FOS_peaks_by_candidate.tsv',allrows)
contact=[]
for l in links:
 cre=interval(l['start'],l['end'])
 for t in tokens:
  pr=interval(t['start38'],t['end38']);prom=interval(t['anchor_start38'],t['anchor_end38'])
  contact.append(dict(subclass=l['cell_type'],element=l['ccre_id'],cre_start=cre[0],cre_end=cre[1],partner_start=pr[0],partner_end=pr[1],overlap_bp=overlap(cre,pr),anchor_start=prom[0],anchor_end=prom[1],curated_TSS_in_anchor=sum(prom[0]<=v<prom[1] for v in T),catlas_proximal_in_anchor_bp=overlap(prom,interval(l['prox_start'],l['prox_end']))))
dump('adult_elements_x_NeuN_contacts.tsv',contact)
print('overlaps',[(d['subclass'],d['overlap_bp']) for d in contact if d['overlap_bp']],'factor hits',[(d['region'],d['catalog'],d['overlaps']) for d in allrows if d['n_peaks']])
assert any(r['region']=='ABC_L5IT_30018453' and r['catalog']=='NCRM5_variant_comparison' and str(r['overlaps']).endswith(':349') for r in allrows)
