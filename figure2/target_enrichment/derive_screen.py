"""Recreate Figure 2 A–C inputs and network-hit membership from frozen fitted estimates."""
from pathlib import Path
import pandas as pd
from locations import FROZEN_NETWORK, OUTPUT, RESULTS

cohorts=("GSE190452","Hodge")
cell_classes=("Astrocytes","Excitatory_Neurons")
output=OUTPUT/"screen_from_fits"
output.mkdir(parents=True,exist_ok=True)
fits=pd.concat([pd.read_table(RESULTS/f"MAST_{co}_{cell}.tsv") for co in cohorts for cell in cell_classes])
keys=["cell_type","family","gene"]
wide=fits.pivot(index=keys,columns="cohort",values=["p","q_family","coef"])
wide.columns=["_".join(col) for col in wide.columns]
wide=wide.reset_index()
wide["coef_rep"]=(wide.q_family_GSE190452.lt(.05)&wide.q_family_Hodge.lt(.05)&
                  (wide.coef_GSE190452*wide.coef_Hodge).gt(0))
edges=pd.read_table(FROZEN_NETWORK/"TF_clock_edges_complete.tsv.gz",usecols=["cell_type","TF","target"]).drop_duplicates()
networks=pd.read_table(FROZEN_NETWORK/"TF_evidence_complete.tsv")
summ=[];hit_tables=[]
for cell in cell_classes:
    g=wide.loc[wide.cell_type.eq(cell)]
    clock=g.loc[g.family.eq("clock")].dropna(subset=["coef_GSE190452","coef_Hodge","q_family_GSE190452","q_family_Hodge"])
    tf=g.loc[g.family.eq("TF") & g.coef_rep,"gene"]
    net=edges.loc[edges.cell_type.eq(cell)]
    backgrounds=set(clock.gene)&set(net.target)
    for co in cohorts:
        backgrounds &= set(pd.read_table(RESULTS/f"control_{co}_{cell}.tsv",usecols=["gene"]).gene)
    hits=net.loc[net.target.isin(backgrounds & set(clock.loc[clock.coef_rep,"gene"])) & net.TF.ne(net.target)]
    summ.append((cell,"coef",len(clock),clock.coef_rep.sum(),len(tf),
                 hits.loc[hits.TF.isin(tf),"TF"].nunique(),len(backgrounds),networks.cell_type.eq(cell).sum()))
    if cell=="Excitatory_Neurons":
        hit_tables.append(hits.rename(columns={"target":"gene"}).assign(contrast="coef")[["cell_type","contrast","TF","gene"]])
screen=pd.DataFrame(summ,columns=["cell_type","contrast","testable_clock","replicated_clock","replicated_TF","linked_TF","network_testable","networks"])
for filename,frame,order in [
    ("Figure2_all_fixed_genes.tsv.gz",wide,keys),
    ("Figure2C_screen.tsv",screen,["cell_type"]),
    ("Figure2_network_hit_membership.tsv.gz",pd.concat(hit_tables),["cell_type","TF","gene"])]:
    frame.sort_values(order).to_csv(output/filename,sep="\t",index=False)
