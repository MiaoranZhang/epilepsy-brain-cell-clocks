"""Replicate-aware Doc2a locus audit. zero-based, half-open mm9 coordinates."""
from pathlib import Path
import os
import csv, gzip, json, datetime
from collections import defaultdict

out=Path(os.environ["CLOCK_DATA_ROOT"]).expanduser().resolve() / "figure4" / "mouse"
prior=out.parent/'mouse_perturbation'
original=out.parent/'mouse_promoter'
source=prior/'public'
output=out/'results';output.mkdir(exist_ok=True)
TSS=133991066
a,b=TSS-100000,TSS+100001
def read(file, header=True):
    with (gzip.open if str(file).endswith('.gz') else open)(file,'rt',encoding='utf-8-sig',newline='') as h:
        yield from (csv.DictReader if header else csv.reader)(h,delimiter='\t')
def write(name, rows):
    with (output/(name+'.tsv')).open('w',encoding='utf8',newline='') as w:
        wr=csv.DictWriter(w,fieldnames=rows[0].keys(),delimiter='\t');wr.writeheader();wr.writerows(rows)
def intersections(xs,ys):
    return [(max(c,e),min(d,f)) for c,d in xs for e,f in ys if c<f and d>e]
def clip(peaks,start,end):
    return intersections(peaks,[(start,end)])
def merge(peaks):
    ret=[]
    for s,e in sorted(peaks):
        if ret and ret[-1][1]>s:ret[-1]=(ret[-1][0],max(ret[-1][1],e))
        else:ret.append((s,e))
    return ret
def distance(s,e,t):
    return max(s-t,t-(e-1),0)
def trace(query,s,e):
    return sum(max(0,min(e,q)-max(s,p))*v for p,q,v in query)/(e-s)
m=list(read(original/'track_manifest.tsv'))
matrix={r['gsm']:r for r in m}
assert len(m)==30
# Reconcile GSM title/SRX with the manifest and locate the exact same biological source for the input.
geo={}
with gzip.open(source/'GSE60192_family.soft.gz','rt') as h:
    for line in h:
        if line.startswith('^SAMPLE = '):gsm=line.strip().split()[-1];geo[gsm]={}
        if line.startswith('!Sample_title = '):geo[gsm]['title']=line.strip().split(' = ')[1]
        if line.startswith('!Sample_relation = SRA:'):geo[gsm]['srx']=line.strip().split('=')[-1]
for r in m:
    assert geo[r['gsm']]['srx']==r['srx']
    assert geo[r['gsm']]['title'].split(', ')[:-1]==geo[r['matched_input']]['title'].split(', ')[:-1]
tx=[]
for v in read(source/'mm9_refGene.txt.gz',False):
    if v[2]!='chr7':continue
    s,e=int(v[4]),int(v[5]);t=s if v[3]=='+' else e-1
    tx.append((s,e,t,v[12],v[1],v[3]))
doc=[t for t in tx if t[3]=='Doc2a']
assert sorted(set(r[2] for r in doc))==[133991066,133991230]
genes=[dict(chrom='chr7',start=s,end=e,tss=t,gene=g,transcript=n,strand=st) for s,e,t,g,n,st in tx if s<b and e>a]
write('transcripts_mm9',genes)
def annotation(s,e):
    nearest=min(distance(s,e,t) for _,_,t,*_ in tx)
    ng=sorted({g for _,_,t,g,_,_ in tx if distance(s,e,t)==nearest})
    prom=sorted({g for _,_,t,g,_,_ in tx if t-2000<e and t+2000>s})
    gb=sorted({g for ts,te,_,g,_,_ in tx if ts<e and te>s})
    in_peak=sorted({g for _,_,t,g,_,_ in tx if s<=t<e})
    return dict(nearest_TSS_genes=','.join(ng),nearest_TSS_bp=nearest,other_or_own_TSS_within_peak=','.join(in_peak),promoters_2kb=','.join(prom),overlapping_gene_bodies=','.join(gb))
meta=['gsm','srx','batch','factor','antibody','state','rna','matched_input']
chips=[r for r in m if r['factor']!='input']
peaks={};cov={};rows=[];sets=defaultdict(list)
for r in m:
    gsm=r['gsm']
    raw=list(read(out/'extended'/(gsm+'_atlas.tsv.gz')))
    cov[gsm]=[(int(v['start']),int(v['end']),float(v['value'])) for v in raw]
    assert all(p<q and q>a and p<b for p,q,v in cov[gsm])
    if r['factor']=='input':continue
    authorfile=next(source.glob(gsm+'*peaks.bed.gz'))
    author=[(int(v[1]),int(v[2])) for v in read(authorfile,False) if v[0]=='chr7' and int(v[1])<b and int(v[2])>a]
    atlas=[(int(v['start']),int(v['end'])) for v in read(out/'extended'/(gsm+'_bed.tsv.gz'))]
    for label,pp in [('author',author),('atlas',atlas)]:
        peaks[(gsm,label)]=pp
        for s,e in pp:rows.append(dict(**{k:r[k] for k in meta},source=label,chrom='chr7',start=s,end=e,midpoint_kb=(s/2+e/2-TSS)/1000,**annotation(s,e)))
    sets[tuple(r[k] for k in ['factor','antibody','state','rna'])].append(gsm)
write('peak_calls_mm9',rows)
union=merge([pe for pp in peaks.values() for pe in pp]);regions=[('promoter',133989066,133993230),('gene_body',133991066,133996219)]
regions += [('R'+str(i+1),s,e) for i,(s,e) in enumerate(union)]
covrows=[];rep=[];regionsumm=[]
for label,s,e in regions:
    ann=annotation(s,e)
    bounds=[s,e]
    for r in chips:
        gsm=r['gsm'];inp=r['matched_input'];chipsig=trace(cov[gsm],s,e);inputsig=trace(cov[inp],s,e)
        ah=clip(peaks[gsm,'author'],s,e);bh=clip(peaks[gsm,'atlas'],s,e)
        covrows.append(dict(region=label,chrom='chr7',start=s,end=e,**{k:r[k] for k in meta},author_hits=len(ah),atlas_hits=len(bh),agreement_bp=sum(y-x for x,y in merge(intersections(ah,bh))),chip_RPM=chipsig,input_RPM=inputsig,ratio=chipsig/inputsig if inputsig else '',difference_RPM=chipsig-inputsig))
    for key,gs in sets.items():
        assert len(gs)==2
        gs=sorted(gs);g,h=gs
        u=intersections(clip(peaks[g,'author'],s,e),clip(peaks[h,'author'],s,e))
        v=intersections(clip(peaks[g,'atlas'],s,e),clip(peaks[h,'atlas'],s,e))
        j=intersections(u,v)
        info=dict(region=label,start=s,end=e,factor=key[0],antibody=key[1],state=key[2],rna=key[3],gsm_1=g,gsm_2=h)
        rep.append(dict(**info,author_rep_overlap_bp=sum(y-x for x,y in merge(u)),atlas_rep_overlap_bp=sum(y-x for x,y in merge(v)),both_callers_both_reps_bp=sum(y-x for x,y in merge(j)),consistent_coordinates=';'.join(str(x)+'-'+str(y) for x,y in merge(j))))
    local=[r for r in rep if r['region']==label]
    measured=[r for r in covrows if r['region']==label]
    regionsumm.append(dict(region=label,chrom='chr7',start=s,end=e,midpoint_kb=(s/2+e/2-TSS)/1000,**ann,author_chips=sum(bool(r['author_hits']) for r in measured),atlas_chips=sum(bool(r['atlas_hits']) for r in measured),author_rep_pairs=sum(bool(r['author_rep_overlap_bp']) for r in local),atlas_rep_pairs=sum(bool(r['atlas_rep_overlap_bp']) for r in local),rep_pairs_both_callers=sum(bool(r['both_callers_both_reps_bp']) for r in local)))
write('signal_by_element_mm9',covrows);write('matched_pair_reproducibility',rep);write('elements_mm9',regionsumm)
assert len(sets)==10
old=list(read(original/'sample_locus_signals.tsv'));cmp={r['gsm']:r for r in old if r['window']=='promoters_union_2kb'}
for r in covrows:
    if r['region']=='promoter':assert abs(r['ratio']-float(cmp[r['gsm']]['chip_over_input']))<1e-8 and not r['atlas_hits'] and not r['author_hits']
ctrl_gsm={r['gsm'] for r in read(original/'positive_control_signals.tsv')}
pos=next(read(original/'positive_control.tsv'));c,e=int(pos['start']),int(pos['end']);positive=[]
for gsm in sorted(ctrl_gsm):
    rr=matrix[gsm];sig=[]
    for acc in [gsm,rr['matched_input']]:
        intervals=[(int(t['start']),int(t['end']),float(t['value'])) for t in read(original/'control_cache'/(acc+'_atlas.tsv.gz'))]
        sig.append(trace(intervals,c,e))
    positive.append(dict(**{k:rr[k] for k in meta},chrom='chr7',start=c,end=e,chip_RPM=sig[0],input_RPM=sig[1],ratio=sig[0]/sig[1]))
write('positive_control',positive)
# Entire region for each stimulated, shRNA-free sample, all 3 antibodies, with input retained separately.
bins=[]
for s in range(a,b-1,250):
    e=min(s+250,b-1)
    for r in chips:
        if r['state']!='stim' or r['rna']!='none':continue
        y=trace(cov[r['gsm']],s,e);x=trace(cov[r['matched_input']],s,e)
        bins.append(dict(gsm=r['gsm'],factor=r['factor'],antibody=r['antibody'],batch=r['batch'],chrom='chr7',start=s,end=e,midpoint_kb=(s/2+e/2-TSS)/1000,chip_RPM=y,input_RPM=x,difference_RPM=y-x))
write('tracks_250bp_mm9',bins)
receipt=dict(utc=datetime.datetime.utcnow().isoformat()+'Z',description='author MACS and ChIP-Atlas MACS2 from same experiments, peak intersection >0 bp; ten matched two-batch pairs across all conditions',window_mm9=['chr7',a,b],n_chip=len(chips),n_input=len(m)-len(chips),element_count=len(union),reproducible_both_callers=[r['region'] for r in regionsumm if r['rep_pairs_both_callers'] and r['region'].startswith('R')])
(output/'receipt.json').write_text(json.dumps(receipt,indent=2))
print(json.dumps(receipt));print('retained peaks',len(rows))
