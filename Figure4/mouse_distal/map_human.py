"""Project contiguous, ungapped UCSC chain blocks and retain base-identical coordinate round trips.
Chain gaps are never joined when assessing intersections. Identity here refers to position, not nucleotide identity.
"""
import csv,gzip
from bisect import bisect_left,bisect_right
from pathlib import Path
import os
from collections import defaultdict
root=Path(os.environ["CLOCK_DATA_ROOT"]).expanduser().resolve() / "figure4" / "mouse"
out=root/'results'
def table(p):
    with (gzip.open if str(p).endswith('.gz') else open)(p,'rt',encoding='utf-8-sig') as f:return list(csv.DictReader(f,delimiter='\t'))
def emit(name, rows):
    with (out/(name+'.tsv')).open('w',newline='',encoding='utf8') as h:
        w=csv.DictWriter(h,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
files=['mm9ToHg19','hg19ToHg38','hg38ToHg19','hg19ToMm9']
chain={}
for f in files:
    v=defaultdict(list)
    for r in table(root/'chain'/(f+'.tsv.gz')):
        v[r['src_chr']].append((int(r['start']),int(r['end']),r['dest_chr'],int(r['dest_start']),int(r['dest_end']),r['strand']=='+'))
    chain[f]={}
    for c,vals in v.items():
        vals.sort();largest=0;rights=[]
        for it in vals:largest=max(largest,it[1]);rights.append(largest)
        chain[f][c]=(vals,[it[0] for it in vals],rights)
def transfer(seg,direction):
    c,s,e,os,oe,plus=seg
    vals,left,right=chain[direction].get(c,([],[],[]))
    for l,r,dc,ds,de,forward in vals[bisect_right(right,s):bisect_left(left,e)]:
        v,w=max(s,l),min(e,r)
        if v>=w:continue
        own=(os+v-s,os+w-s) if plus else (oe-(w-s),oe-(v-s))
        dest=(ds+v-l,ds+w-l) if forward else (de-(w-l),de-(v-l))
        yield (dc,*dest,*own,plus==forward)
def extend(segs,direction):
    return sorted(set(q for seg in segs for q in transfer(seg,direction)))
def merge(segments):
    ans=[]
    for s,e in sorted(segments):
        if ans and ans[-1][1]>=s:ans[-1]=(ans[-1][0],max(ans[-1][1],e))
        else:ans.append((s,e))
    return ans
rows=[];summ=[]
for r in table(out/'elements_mm9.tsv'):
    name,s,e=r['region'],int(r['start']),int(r['end'])
    m=('chr7',s,e,s,e,True)
    forward=extend(extend([m],files[0]),files[1])
    recovered=[]
    for hc,hs,he,ms,me,mp in forward:
        if hc!='chr16':continue
        # In the reverse traversal track offsets relative to human coordinates.
        h=(hc,hs,he,hs,he,True)
        reverse=extend(extend([h],files[2]),files[3])
        for c,x,y,u,v,revplus in reverse:
            expected=(ms+u-hs,ms+v-hs) if mp else (me-(v-hs),me-(u-hs))
            if c=='chr7' and (x,y)==expected and mp==revplus:recovered.append((x,y,hc,u,v,mp))
    kept=sorted(set(recovered))
    for x,y,hc,u,v,mp in kept:
        rows.append(dict(region=name,mm9_chr='chr7',mm9_start=x,mm9_end=y,hg38_chr=hc,hg38_start=u,hg38_end=v,strand='+' if mp else '-'))
    tohuman=merge([(x[3],x[4]) for x in forward if x[0]=='chr16'])
    final=merge([(q[0],q[1]) for q in kept])
    n=sum(j-i for i,j in final)
    summ.append(dict(region=name,mm9_start=s,mm9_end=e,mm9_bp=e-s,aligned_to_hg38_chr16_bp=sum(j-i for i,j in tohuman),roundtrip_matching_bp=n,roundtrip_fraction=n/(e-s),n_blocks=len(kept),hg38_chip_support='not_measured_by_coordinate_projection'))
emit('reciprocal_segments_mm9_hg38',rows);emit('reciprocal_coverage',summ)
print('recovered segments',len(rows),'; with coverage',sum(v['roundtrip_matching_bp']>0 for v in summ),'of',len(summ))

human=root.parent/'human'
links=table(human/'doc2a_links.tsv'); ccres=table(human/'local_ccres.tsv')
# Use only aligned nucleotides; a gap inside the projected span does not count as overlap.
ov=lambda l,r,a,b:max(0,min(r,b)-max(l,a))
cross=[]
for label in sorted(set(r['region'] for r in rows)):
    blocks=merge([(r['hg38_start'],r['hg38_end']) for r in rows if r['region']==label])
    for kind,features in [('local IT cCRE',ccres),('distal DOC2A link',links)]:
        for c in features:
            n=sum(ov(s,e,int(c['start']),int(c['end'])) for s,e in blocks)
            if n:cross.append(dict(region=label,type=kind,cell_type=c['cell_type'],ccre_id=c['ccre_id'],hg38_start=c['start'],hg38_end=c['end'],overlap_bp=n))
if cross:emit('reciprocal_human_IT_intersections',cross)
prior=root.parent/'mouse_perturbation'
original=root.parent/'mouse_promoter'
man=[v for v in table(original/'track_manifest.tsv') if v['factor']!='input']
peaks={}
atlas=table(root/'atlas_wider_peaks.tsv.gz')
for v in man:
    g=v['gsm']
    with gzip.open(next((prior/'public').glob(g+'*peaks.bed.gz')),'rt') as f:
        pp=[line.split('\t')[:3] for line in f if line.startswith('chr7\t')]
    peaks[g,'author']=[(int(y),int(z)) for x,y,z in pp]
    peaks[g,'atlas']=[(int(a['start']),int(a['end'])) for a in atlas if a['gsm']==g]
backsum=[];evidence=[];segments=[]
occupancy=table(root.parent/'occupancy'/'peak_overlap.tsv')
def source_peak(kind):
    v=next(v for v in occupancy if v['dataset']==kind and v['region']=='RefSeq_promoter_union')
    return (int(v['nearest_start']),int(v['nearest_end']))
cons=source_peak('consensus');nc=source_peak('NCRM5')
az=next(v for v in table(human/'ABC_NCRM5_FOS.tsv') if v['CellType']=='L5IT' and v['TargetGene']=='DOC2A')
abc=(int(az['start']),int(az['end']))
assert abc==(30018453,30018952)
extra=[('ITL5_ABC','cCRE_180037',*abc),('ITL5_ABC_and_NCRM5_FOS','cCRE_180037_FOS_intersection',max(abc[0],nc[0]),min(abc[1],nc[1])),('NCRM5_FOS','NCRM5_peak',*nc),('hybrid_consensus_FOS','consensus_peak',*cons)]
assert extra[1][3]-extra[1][2]==349
for v in links+[dict(cell_type=t,ccre_id=n,start=l,end=r) for t,n,l,r in extra]:
    n=v['ccre_id'];sc=v['cell_type'];s,e=int(v['start']),int(v['end'])
    mm=extend(extend([('chr16',s,e,s,e,True)],files[2]),files[3])
    kept=[]
    for c,x,y,u,w,sign in mm:
        if c!='chr7':continue
        for hc,hs,he,ms,me,revsign in extend(extend([('chr7',x,y,x,y,True)],files[0]),files[1]):
            expected=(u+ms-x,u+me-x) if sign else (w-(me-x),w-(ms-x))
            if hc=='chr16' and (hs,he)==expected and sign==revsign:kept.append((ms,me,hs,he))
    hs=merge([(a,b) for _,_,a,b in kept]);mb=merge([(x,y) for x,y,_,_ in kept])
    frac=sum(y-x for x,y in hs)
    assert all(x>=131991066 and y<=135991067 for x,y in mb)
    for x,y,hr,hq in sorted(set(kept)):segments.append(dict(cell_type=sc,ccre_id=n,hg38_start=hr,hg38_end=hq,mm9_start=x,mm9_end=y))
    hit={}
    for proc in ['author','atlas']:
        which=[r['gsm'] for r in man if any(ov(x,y,l,h) for x,y in mb for l,h in peaks[r['gsm'],proc])]
        hit[proc]=len(which) if frac else ''
        for g in which:evidence.append(dict(cell_type=sc,ccre_id=n,source=proc,gsm=g))
    map1=sum(y-x for x,y in merge([(v[3],v[4]) for v in mm]))
    backsum.append(dict(cell_type=sc,ccre_id=n,hg38_start=s,hg38_end=e,source_bp=e-s,one_way_aligned_bp_any_chr=map1,one_way_mouse_chromosomes=','.join(sorted({v[0] for v in mm})),aligned_src_bp=frac,aligned_fraction=frac/(e-s),mm9_chrom='chr7' if mb else '',mm9_min=min((x for x,y in mb),default=''),mm9_max=max((y for x,y in mb),default=''),n_author_ChIP=hit['author'],n_atlas_ChIP=hit['atlas'],n_ChIP_checked=20 if frac else 0))
emit('human_linked_elements_mouse_occupancy',backsum)
if evidence:emit('human_linked_elements_mouse_peak_hits',evidence)
if segments:emit('human_linked_elements_aligned_segments',segments)
print(backsum)
