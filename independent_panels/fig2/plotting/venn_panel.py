"""Draw the area-proportional Figure 2C Venn diagram from the two frozen TF sets."""
from pathlib import Path
import math

import fitz
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import numpy as np
import pandas as pd
from scipy.optimize import brentq


from locations import OUTPUT, RESULTS, FROZEN_NETWORK
PANELS = OUTPUT / "panels"
INPUT = RESULTS
FROZEN = FROZEN_NETWORK
DATA = OUTPUT / "tables"
CW, CH = 193, 197
INK, TEAL = "#192D3C", "#007D80"
NAMES = {"C1": "C_link"}
plt.rcParams.update({"font.family":"Arial", "font.weight":"bold", "font.size":8,
                     "text.color":INK, "axes.unicode_minus":True,
                     "pdf.fonttype":42, "savefig.facecolor":"white"})


def inputs():
    cell_class = "Excitatory_Neurons"
    genes = pd.read_table(INPUT / "Figure2_all_fixed_genes.tsv.gz")
    genes = genes.loc[genes.cell_type.eq(cell_class)].copy()
    assert not genes.duplicated(["family","gene"]).any()
    replicated = (genes.q_family_GSE190452.lt(.05) & genes.q_family_Hodge.lt(.05)
                  & genes.coef_GSE190452.mul(genes.coef_Hodge).gt(0))
    assert (replicated == genes.coef_rep).all()
    clock = set(genes.loc[replicated & genes.family.eq("clock"), "gene"])
    regulators = set(genes.loc[replicated & genes.family.eq("TF"), "gene"])

    networks = pd.read_table(FROZEN/"TF_evidence_complete.tsv",usecols=["cell_type","TF"])
    networks = set(networks.loc[networks.cell_type.eq(cell_class),"TF"])
    edges = pd.read_table(FROZEN/"TF_clock_edges_complete.tsv.gz",usecols=["cell_type","TF","target"])
    edges = edges.loc[edges.cell_type.eq(cell_class) & edges.TF.ne(edges.target),["TF","target"]].drop_duplicates()
    all_hits = edges.loc[edges.TF.isin(networks) & edges.target.isin(clock)].copy()
    frozen_hits = pd.read_table(INPUT/"Figure2_network_hit_membership.tsv.gz")
    frozen_hits = frozen_hits.query("cell_type == @cell_class and contrast == 'coef'")[["TF","gene"]]
    assert set(all_hits.itertuples(index=False,name=None))==set(frozen_hits.itertuples(index=False,name=None))
    with_target = set(all_hits.TF)
    both = regulators & with_target
    linked = all_hits.loc[all_hits.TF.isin(both)].copy()
    assert not linked.duplicated().any()
    linked["TFs_per_target_among_linked_TFs"] = linked.groupby("target").TF.transform("nunique")
    tf_sets = pd.DataFrame(index=sorted(regulators | networks))
    tf_sets.index.name = "TF"
    tf_sets["concordant_TF"] = tf_sets.index.isin(regulators)
    tf_sets["frozen_network"] = tf_sets.index.isin(networks)
    tf_sets["predicts_a_concordant_clock_gene"] = tf_sets.index.isin(with_target)
    tf_sets["linked_TF"] = tf_sets.index.isin(both)
    tf_sets.to_csv(DATA/"C1_tf_membership.csv")
    counts = dict(diff_genes=len(clock), diff_TFs=len(regulators), with_target=len(with_target),
                  linked=len(both), only_diff=len(regulators-with_target),
                  only_target=len(with_target-regulators), networks=len(networks),
                  linked_targets=linked.target.nunique(), linked_edges=len(linked))
    pd.Series(counts,name="count").rename_axis("category").to_csv(DATA/"C_screen_counts.csv")
    check = pd.read_table(INPUT/"Figure2C_screen.tsv").query("cell_type==@cell_class and contrast=='coef'").squeeze()
    assert (check.replicated_clock,check.replicated_TF,check.linked_TF,check.networks)==(
        counts["diff_genes"],counts["diff_TFs"],counts["linked"],counts["networks"])
    assert (counts["with_target"],counts["linked_targets"],counts["linked_edges"])==(61,146,298)
    linked.sort_values(["TF","target"]).to_csv(DATA/"C_predicted_edges.csv",index=False)
    return counts


def panel(width,height,letter,title):
    fig = plt.figure(figsize=(width/72,height/72),facecolor="white")
    ax = fig.add_axes([0,0,1,1],xlim=(0,width),ylim=(height,0))
    ax.set_axis_off()
    txt(ax,3.1,8.7,letter,12,ha="left")
    txt(ax,19,9.1,title,9.5,ha="left")
    return fig,ax


def txt(ax,x,y,value,size=8,ha="center",**kwargs):
    opts=dict(color=INK,va="center",ha=ha,fontsize=size,clip_on=False)
    opts.update(kwargs)
    return ax.text(x,y,value,**opts)


def save(fig,key):
    fig.canvas.draw()
    renderer=fig.canvas.get_renderer()
    frame=fig.bbox
    for ax in fig.axes:
        for label in ax.texts:
            box=label.get_window_extent(renderer)
            assert (box.x0>=frame.x0-.3 and box.x1<=frame.x1+.3
                    and box.y0>=frame.y0-.3 and box.y1<=frame.y1+.3), (key,label.get_text(),box.bounds)
    p=PANELS/(NAMES[key]+".pdf")
    fig.savefig(p,facecolor="white",metadata={"Title":NAMES[key]})
    plt.close(fig)
    with fitz.open(p) as doc:
        doc[0].get_pixmap(dpi=300,alpha=False).save(p.with_suffix(".png"))


def overlap_area(distance,ra,rb):
    x=(distance**2+ra**2-rb**2)/(2*distance)
    y=distance-x
    return ra**2*math.acos(np.clip(x/ra,-1,1))+rb**2*math.acos(np.clip(y/rb,-1,1))-distance*math.sqrt(max(ra**2-x**2,0))


def overlap_panel(count):
    fig,ax=panel(CW,CH,"C","TFs linked to clock genes")
    left,right,both=count["diff_TFs"],count["with_target"],count["linked"]
    # Both circles represent TFs. Radius and center distance give exactly these set and overlap areas.
    ra=49.9; rb=ra*math.sqrt(right/left); common=math.pi*ra**2*both/left
    d=brentq(lambda x:overlap_area(x,ra,rb)-common,ra-rb+1e-8,ra+rb-1e-8)
    assert np.isclose(overlap_area(d,ra,rb)/(math.pi*ra**2),both/left)
    x1=(CW-ra-d-rb)/2+ra;x2=x1+d;y=111.7
    txt(ax,47,32,str(left),15,color="#375D73")
    txt(ax,47,46,"Differential TFs",7.8)
    txt(ax,47,55,"in both cohorts",7.8)
    txt(ax,144,32,str(right),15,color="#936822")
    txt(ax,144,45,"TFs with a predicted",7.8)
    txt(ax,144,54,f"target among the {count['diff_genes']}",7.8)
    txt(ax,144,63,"differential clock genes",7.8)
    l=Circle((x1,y),ra,facecolor="#D6E4EC",edgecolor="#809EAD",linewidth=.85)
    r=Circle((x2,y),rb,facecolor="#FAE0AF",edgecolor="#CA9A54",linewidth=.85)
    ax.add_patch(l);ax.add_patch(r)
    intersection=Circle((x2,y),rb,facecolor=TEAL,edgecolor="none",zorder=2)
    intersection.set_clip_path(l.get_path(),l.get_transform());ax.add_patch(intersection)
    txt(ax,x1-4,y,str(count["only_diff"]),13.2,color="#31556A")
    txt(ax,x2+4,y,str(count["only_target"]),11.8,color="#78551F")
    chord=(d*d+ra*ra-rb*rb)/(2*d)
    xch=x1+chord;ych=y+math.sqrt(ra*ra-chord*chord)
    ax.plot([xch,xch],[ych+1.2,166],color=TEAL,lw=.95,zorder=3)
    txt(ax,xch,177,f"{both} linked TFs",11.75,color=TEAL)
    save(fig,"C1")


if __name__ == "__main__":
    PANELS.mkdir(exist_ok=True)
    DATA.mkdir(exist_ok=True)
    overlap_panel(inputs())
