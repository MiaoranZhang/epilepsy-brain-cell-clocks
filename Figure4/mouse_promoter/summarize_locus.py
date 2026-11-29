from pathlib import Path
import os
import gzip
import numpy as np
import pandas as pd

home=Path(os.environ["CLOCK_DATA_ROOT"]).expanduser().resolve() / "figure4" / "mouse_promoter"
source=home.parent/"mouse_perturbation"/"public"
samples=pd.read_csv(home/"track_manifest.tsv",sep="\t",keep_default_na=False)
chrom="chr7";lo=133982000;hi=134015000
tss1=133991066;tss2=133991230;end=133996219
windows={"promoters_union_2kb":(tss1-2000,tss2+2000),"core_both_250bp":(tss1-250,tss2+250),"gene_body":(tss1,end),"B3_FOSB_intragenic_peak":(133994471,133994634),"adjacent_TSS_region":(134005350,134006000)}
control=pd.read_csv(home/"positive_control.tsv",sep="\t").iloc[0]
mplfiles={}
def read_vector(gsm,kind,directory,begin,finish):
    key=(gsm,kind,directory,begin,finish)
    if key not in mplfiles:
        path=home/directory/f"{gsm}_{kind}.tsv.gz"
        frame=pd.read_csv(path,sep="\t")
        a=np.zeros(finish-begin,dtype=float)
        last=begin
        for r in frame.itertuples():
            left=max(begin,int(r.start));right=min(finish,int(r.end))
            if left<right:
                if left<last:raise ValueError("Overlapping intervals in bigWig")
                a[left-begin:right-begin]=float(r.value);last=right
        assert np.isfinite(a).all()
        mplfiles[key]=a
    return mplfiles[key]
rows=[];overlaps=[]
for r in samples[samples.factor!="input"].itertuples():
    origin=pd.read_csv(next(source.glob(r.gsm+"*peaks*")),header=None,sep="\t").iloc[:,:3]
    origin.columns=["chrom","start","end"]
    atlas=pd.read_csv(home/f"locus_cache/{r.gsm}_bed.tsv.gz",sep="\t")
    for name,(start,stop) in windows.items():
        index=slice(start-lo,stop-lo)
        av=read_vector(r.gsm,"atlas","locus_cache",lo,hi)[index].mean()
        inp=read_vector(r.matched_input,"atlas","locus_cache",lo,hi)[index].mean()
        geo=read_vector(r.gsm,"geo","locus_cache",lo,hi)[index].mean()
        vals=dict(gsm=r.gsm,srx=r.srx,batch=r.batch,state=r.state,rna=r.rna,factor=r.factor,antibody=r.antibody,matched_input=r.matched_input,window=name,start=start,end=stop)
        for who,peaks in [("geo",origin),("atlas",atlas)]:
            hits=peaks[(peaks.chrom==chrom)&(peaks.start<stop)&(peaks.end>start)]
            vals[who+"_peaks"]=len(hits)
            for v in hits.itertuples():overlaps.append(dict(gsm=r.gsm,factor=r.factor,batch=r.batch,state=r.state,rna=r.rna,window=name,source=who,start=v.start,end=v.end))
        rows.append(dict(**vals,geo_normalized_mean=geo,atlas_chip_RPM=av,atlas_input_RPM=inp,chip_over_input=av/inp if inp else np.nan,chip_minus_input=av-inp))
stats=pd.DataFrame(rows);stats.to_csv(home/"sample_locus_signals.tsv",sep="\t",index=False,encoding="utf-8-sig")
pd.DataFrame(overlaps).to_csv(home/"overlapping_peaks.tsv",sep="\t",index=False,encoding="utf-8-sig")
checks=[]
for gsm in control.source_gsm.split(","):
    row=samples.set_index("gsm").loc[gsm]
    av=read_vector(gsm,"atlas","control_cache",int(control.start),int(control.end)).mean()
    inp=read_vector(row.matched_input,"atlas","control_cache",int(control.start),int(control.end)).mean()
    checks.append(dict(gsm=gsm,factor=row.factor,batch=row.batch,mean_RPM=av,input_mean_RPM=inp,ratio=av/inp))
pd.DataFrame(checks).to_csv(home/"positive_control_signals.tsv",sep="\t",index=False)
print("Peak counts, not number of independent experiments")
print(stats.groupby("window")[["geo_peaks","atlas_peaks"]].sum().to_string())
print(stats[(stats.window=="promoters_union_2kb")].pivot_table(index=["rna","state","factor","antibody"],columns="batch",values="chip_over_input").round(2).to_string())
print(pd.DataFrame(checks).round(2).to_string(index=False))
