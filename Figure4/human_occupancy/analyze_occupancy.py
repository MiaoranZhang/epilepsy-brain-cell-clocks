"""Human DOC2A locus -- exact hg38 interval overlaps and per-library signal."""
from pathlib import Path
import os
import gzip,csv,statistics
root=Path(os.environ["CLOCK_DATA_ROOT"]).expanduser().resolve() / "figure4" / "occupancy"
os.chdir(root)
def read(p):
    op=gzip.open if str(p).endswith('.gz') else open
    with op(p,'rt',encoding='utf-8-sig') as f:return list(csv.DictReader(f,delimiter='\t'))
def write(p,rows):
    if not rows:return
    with open(p,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0],delimiter='\t');w.writeheader();w.writerows(rows)
control=read('technical_control.tsv')[0]
# Minus-strand DOC2A TSSs are represented by the occupied 0-based base.
windows={'RefSeq_promoter_union':(30009026,30015596),'DOC2A_near_FOS_consensus':(30019026,30019891),'NCRM5_peak':(30018603,30019104),
         'IT_nearest_accessible_to_FOSpeak':(30018453,30018952),'IT_proximal_CRE':(30021456,30021955),
         'ITL4_distal_CRE':(29894282,29894781),'ITL5_distal_CRE':(30416831,30417330),
         'technical_control':(int(control['start']),int(control['end']))}
peaks={}
for tag,name in [('consensus','consensus_FOS.bed.gz'),('NCRM5','GSE292529_NCRM5_FOSHuvsCh_Peaks.bed.gz')]:
    with gzip.open(name,'rt') as f:
        peaks[tag]=[(int(s[1]),int(s[2]),s[3] if len(s)>3 else 'NA',s[4] if len(s)>4 else 'NA') for s in csv.reader(f,delimiter='\t') if s[0]=='chr16']
ov=[]
for region,(lo,hi) in windows.items():
    for tag,ls in peaks.items():
        r=sorted(ls,key=lambda p:(max(0,lo-p[1],p[0]-hi),-max(0,min(hi,p[1])-max(lo,p[0]))))[0]
        ov.append(dict(region=region,chrom='chr16',start=lo,end=hi,dataset=tag,overlap_n=sum(1 for x in ls if x[0]<hi and lo<x[1]),nearest_start=r[0],nearest_end=r[1],overlap_bp=max(0,min(hi,r[1])-max(lo,r[0])),gap_bp=max(0,lo-r[1],r[0]-hi),peak_ID=r[2],source_calls=r[3]))
write('peak_overlap.tsv',ov)
m=read('sample_manifest.tsv');headers={r['gsm']:float(r['sumData']) for r in read('track_headers.tsv')}
def average(ls,a,b):
    return sum(max(0,min(b,e)-max(a,s))*v for s,e,v in ls)/(b-a)
raw=[];bins=[]
for row in m:
    gsm=row['gsm'];data=read(Path('cache')/(gsm+'.tsv.gz'))+read(Path('cache')/(gsm+'_ITL5.tsv.gz'))
    bypart={}
    for r in data:bypart.setdefault(r['region'],[]).append((int(r['start']),int(r['end']),float(r['signal'])))
    multiplier=1e9/headers[gsm]
    for region,(a,b) in windows.items():
        k='technical' if region=='technical_control' else 'ITL5_distal' if region=='ITL5_distal_CRE' else 'locus'
        val=average(bypart.get(k,[]),a,b)
        raw.append(dict(gsm=gsm,material=row['material'],line=row['line'],state=row['state'],rep=row['rep'],factor=row['factor'],window=region,start=a,end=b,raw_mean=val,global_area_per_billion=val*multiplier))
    for label,a,b,k in [('proximal',30005000,30029000,'locus'),('ITL4',29892000,29897000,'locus'),('ITL5',30414800,30418800,'ITL5_distal')]:
        for start in range(a,b,200):
            bins.append(dict(gsm=gsm,material=row['material'],line=row['line'],state=row['state'],rep=row['rep'],factor=row['factor'],segment=label,start=start,end=start+200,global_area_per_billion=average(bypart.get(k,[]),start,start+200)*multiplier))
write('library_window_means.tsv',raw);write('plot_bins_200bp.tsv',bins)
def key(r):return (r['material'],r['line'],r['state'],r['rep'],r['window'])
ctl={key(r):r for r in raw if r['factor']=='IgG'}
assert len(ctl)==sum(r['factor']=='IgG' for r in raw)
matched=[]
for r in raw:
    if r['factor']!='FOS':continue
    if key(r) not in ctl:
        assert r['gsm']=='GSM9987140' and r['material']=='NCRM5_FOSCh'
        continue
    c=ctl[key(r)];cval=c['global_area_per_billion'];fv=r['global_area_per_billion']
    matched.append(dict(material=r['material'],line=r['line'],state=r['state'],rep=r['rep'],window=r['window'],FOS_GSM=r['gsm'],IgG_GSM=c['gsm'],FOS=fv,IgG=cval,FOS_minus_IgG=fv-cval,ratio=fv/cval if cval else None))
write('matched_FOS_IgG.tsv',matched)
groups={}
for r in matched:groups.setdefault((r['material'],r['state'],r['window']),[]).append(r)
stats=[]
for (material,state,w),rows in groups.items():
    ratios=[r['ratio'] for r in rows if r['ratio'] is not None]
    stats.append(dict(material=material,state=state,window=w,n_pairs=len(rows),n_FOS_above_IgG=sum(r['FOS']>r['IgG'] for r in rows),n_equal=sum(r['FOS']==r['IgG'] for r in rows),median_FOS_minus_IgG=statistics.median(r['FOS_minus_IgG'] for r in rows),n_nonzero_IgG=len(ratios),median_ratio_finite=statistics.median(ratios) if ratios else None,ratio_of_means=sum(r['FOS'] for r in rows)/sum(r['IgG'] for r in rows) if sum(r['IgG'] for r in rows) else None))
write('condition_windows.tsv',stats)
print('Libraries per series material', {k:sum(r['material']==k for r in m) for k in sorted(set(r['material'] for r in m))})
for r in stats:
    if r['state']=='2hrKCl': print(r['material'],r['window'],r['n_FOS_above_IgG'],r['n_pairs'],round(r['ratio_of_means'],3) if r['ratio_of_means'] else None)
