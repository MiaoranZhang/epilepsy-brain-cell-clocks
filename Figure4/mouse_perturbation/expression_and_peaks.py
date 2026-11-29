"""Read author-processed GEO expression and peak files. Genome coordinates are 0-based, half-open."""
from pathlib import Path
import os
import csv, gzip, hashlib, re
import numpy as np
import pandas as pd
from scipy.stats import t, false_discovery_control

out=Path(os.environ["CLOCK_DATA_ROOT"]).expanduser().resolve() / "figure4" / "mouse_perturbation"
folder=out/"public"
out.mkdir(parents=True, exist_ok=True)
def save(data,path):
    data.to_csv(out/path,sep="\t",index=False,encoding="utf-8-sig")
def geo_rows(path):
    with gzip.open(path,"rt",encoding="utf-8") as h:
        for row in csv.reader(h,delimiter="\t"):
            if row:
                yield row
matfile=folder/"GSE60049_series_matrix.txt.gz"
mat=pd.read_csv(matfile,comment="!",sep="\t",index_col=0)
geo={}
for row in geo_rows(matfile):
    if row[0] in ("!Sample_title","!Sample_geo_accession"): geo[row[0]]=row[1:]
    if row[0]=="!series_matrix_table_begin": break
meta=pd.DataFrame({"array":geo["!Sample_geo_accession"],"title":geo["!Sample_title"]})
groups=meta.title.str.extract(r"^(c-Fos|control) shRNA, (\d+)hr KCl, biorep (\d+)$")
groups.columns=["treatment","hours","bio_rep"]
meta=pd.concat([meta,groups],axis=1)
assert not groups.isna().any().any() and list(mat.columns)==list(meta.array)
assert np.all(mat.to_numpy()>0) and meta.groupby(["hours","treatment"]).size().eq(2).all()
annotation={}
for row in geo_rows(folder/"GPL1261.annot.gz"):
    if len(row)>2 and row[2] in ("Fos","Doc2a"): annotation[row[0]]=row[2]
assert annotation=={"1423100_at":"Fos","1436862_at":"Doc2a"}
measurements=meta.copy()
models=[]
hours=[0,1,3,6]
combos=[(st,str(hour)) for st in ["c-Fos","control"] for hour in hours]
X0=np.column_stack([((meta.treatment==st)&(meta.hours==hr)).astype(float) for st,hr in combos])
# Preserve the archived model identifiers. The manuscript reports both blocked and unblocked contrasts.
for probe,gene in annotation.items():
    y=np.log2(mat.loc[probe].to_numpy(dtype=float))
    measurements[gene+"_log2"]=y
    for block in [False,True]:
        X=np.column_stack([X0,meta.bio_rep.eq("2")]) if block else X0
        beta=np.linalg.lstsq(X,y,rcond=None)[0]
        df=len(y)-np.linalg.matrix_rank(X)
        cov=np.linalg.inv(X.T@X)*sum((y-X@beta)**2)/df
        contrasts=np.eye(8)[:4]-np.eye(8)[4:]
        contrasts=np.vstack([contrasts,contrasts.mean(axis=0)])
        for index,L in enumerate(contrasts):
            if block:L=np.r_[L,0.]
            ef=float(L@beta); se=np.sqrt(L@cov@L)
            models.append(dict(gene=gene,probe=probe,mode="biorep_number_sensitivity" if block else "time_group_primary",hours=str(hours[index]) if index<4 else "equal_weight_four_times",n_per_group_time=2,log2FC=ef,ratio=2**ef,lower=ef-t.ppf(.975,df)*se,upper=ef+t.ppf(.975,df)*se,p=2*t.sf(abs(ef/se),df)))
model=pd.DataFrame(models)
model["q_four_times"]=np.nan
for _,g in model[model.hours!="equal_weight_four_times"].groupby(["gene","mode"]):
    model.loc[g.index,"q_four_times"]=false_discovery_control(g.p)
save(model,"GSE60049_contrasts.tsv")
save(measurements,"GSE60049_measurements.tsv")

ref=pd.read_csv(folder/"mm9_refGene.txt.gz",sep="\t",header=None)
genes=ref[ref[12].eq("Doc2a")]
assert set(genes[2])=={"chr7"} and set(genes[3])=={"+"}
starts=np.sort(genes[4].unique())
start,end=genes[4].min(),genes[5].max()
all_chr=ref[ref[2].eq("chr7")].copy()
all_chr["tss"]=np.where(all_chr[3]=="+",all_chr[4],all_chr[5]-1)
occupancy=[]
for path in sorted(folder.glob("*peaks.bed.gz")):
    regions=pd.read_csv(path,header=None,sep="\t",usecols=[0,1,2])
    reg=regions[regions[0].eq("chr7")].copy()
    # Geometric distance to the edge of a peak; zero when the TSS is in the peak.
    reg["dist"]=np.minimum.reduce([np.maximum.reduce([reg[1]-s,s-reg[2],np.zeros(len(reg))]) for s in starts])
    best=reg.loc[reg.dist.idxmin()]
    body=reg[(reg[1]<end)&(reg[2]>start)]
    tssgenes=sorted(set(all_chr.loc[(all_chr.tss>=best[1]) & (all_chr.tss<best[2]),12]))
    name=path.name
    occupancy.append(dict(accession=name.split("_")[0],batch=name.split("_")[2],state="unstimulated" if "_un_" in name else "stimulated",rna="control_shRNA" if "ctrlRNAi" in name else "Fos_KD" if "cFRNAi" in name else "Fosb_KD" if "FBRNAi" in name else "no_shRNA",factor="Fosb" if "_FOSB_" in name else "Fos",number_of_peaks=len(regions),promoter_any_TSS_2kb=int(any(((reg[1]<s+2000)&(reg[2]>s-2000)).any() for s in starts)),body_hits=len(body),nearest_peak_start=int(best[1]),nearest_peak_end=int(best[2]),distance_bp=int(best.dist),other_genes_with_TSS_in_nearest_peak=",".join(tssgenes),file=name))
peaks=pd.DataFrame(occupancy)
assert len(peaks)==20 and len(starts)==2
save(peaks,"GSE60192_peak_overlaps.tsv")
urls={"GSE60049_series_matrix.txt.gz":"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE60nnn/GSE60049/matrix/GSE60049_series_matrix.txt.gz","GPL1261.annot.gz":"https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL1nnn/GPL1261/annot/GPL1261.annot.gz","GSE60192_family.soft.gz":"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE60nnn/GSE60192/soft/GSE60192_family.soft.gz","mm9_refGene.txt.gz":"https://hgdownload.soe.ucsc.edu/goldenPath/mm9/database/refGene.txt.gz"}
with gzip.open(folder/"GSE60192_family.soft.gz","rt") as f:
    for line in f:
        if line.startswith("!Sample_supplementary_file") and "_peaks.bed.gz" in line:
            url=line.split(" = ")[1].strip().replace("ftp://","https://")
            urls[url.split("/")[-1]]=url
save(pd.DataFrame([{"file":p.name,"url":urls[p.name],"sha256":hashlib.sha256(p.read_bytes()).hexdigest()} for p in sorted(folder.iterdir())]),"data_sources.tsv")
print(model[model.gene=="Doc2a"].round(4).to_string(index=False))
print(peaks.groupby("factor")[["promoter_any_TSS_2kb","body_hits"]].sum())
print("TSSs:",starts.tolist(),"gene locus",start,end)
