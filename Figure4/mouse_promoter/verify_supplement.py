"""Cross-check the GEO array block labels with Malik et al., Supplementary Table 2 (PMC4297619)."""
from pathlib import Path
import os
import re
import openpyxl
import pandas as pd
import numpy as np
out=Path(os.environ["CLOCK_DATA_ROOT"]).expanduser().resolve() / "figure4" / "mouse_promoter"
work=openpyxl.load_workbook(out/"Supplementary_Table_2.xlsx",read_only=True,data_only=True)
m=pd.read_csv(out.parent/"mouse_perturbation"/"GSE60049_measurements.tsv",sep="\t")
data=pd.read_csv(out.parent/"mouse_perturbation"/"public/GSE60049_series_matrix.txt.gz",sep="\t",index_col=0,comment="!")
sheet=pd.DataFrame(work.worksheets[0].values)
sheet.columns=sheet.iloc[0];sheet=sheet.iloc[1:].set_index("probe.set")
rows=[]
for col in sheet.columns:
    match=re.fullmatch(r"(ctrlRNAi|cFosRNAi)_B(\d+)_(\d+)hr",str(col))
    if not match:continue
    tr,rep,hr=match.groups()
    meta=m[(m.treatment==("control" if tr=="ctrlRNAi" else "c-Fos"))&(m.bio_rep==int(rep))&(m.hours==int(hr))]
    assert len(meta)==1
    gsm=meta.iloc[0]["array"]
    vals=pd.to_numeric(sheet[col],errors="coerce").dropna()
    pairs=pd.DataFrame({"sup":vals}).join(data[gsm],how="inner").dropna()
    err=(pairs.sup-pairs[gsm]).abs()
    rows.append(dict(supplement_column=col,geo=gsm,comparisons=len(err),exact=int((err<1e-8).sum()),maximum_difference=err.max()))
check=pd.DataFrame(rows);assert len(check)==16 and check.exact.eq(check.comparisons).all()
check.to_csv(out/"biological_block_check.tsv",sep="\t",index=False)
print("Probe checks",check.comparisons.sum(),len(check),check.comparisons.min(),check.maximum_difference.max())
for sh in work:
    matches=[]
    for j,row in enumerate(sh.values,1):
        for v in row:
            if v is None:continue
            if re.search(r"\bdoc2a\b|1436862_at|\b13446\b|double c2,? alpha",str(v),re.I):matches.append(j)
    print(sh.title,"hits",set(matches))
    assert not matches
