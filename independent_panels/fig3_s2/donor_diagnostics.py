"""Draw standalone diagnostic panels S2C, S2D, and the four-factor donor heatmap S2E."""
from pathlib import Path

from matplotlib import colors
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

INK, MUTED, TEAL, PURPLE = "#192D3C", "#566874", "#007D80", "#81649A"
plt.rcParams.update({"font.family":"Arial","font.weight":"bold","pdf.fonttype":42,
                     "text.color":INK,"xtick.color":INK,"ytick.color":INK,
                     "axes.edgecolor":INK,"axes.labelcolor":INK,"axes.labelweight":"bold"})

def page(letter, title, h):
    fig=plt.figure(figsize=(595/72,h/72),facecolor="white")
    fig.text(9/595,1-7/h,letter,size=12,va="top")
    fig.text(29/595,1-8.5/h,title,size=10,va="top")
    return fig

def render(fig,path):
    fig.savefig(path,facecolor="white")
    fig.savefig(path.with_suffix(".png"),facecolor="white",dpi=320)
    plt.close(fig)

def prob(p):
    return f"{p:.2e}" if p<.001 else f"{p:.3f}"

def diagnostic_panel():
    f = pd.read_csv(TABLES/"L5_ET_sensitivity.tsv",sep="\t").query("gene=='FOS'").set_index("mode")
    mode=["all","omit_GSE190452","omit_HBCC","omit_Hodge","omit_HVS","omit_largest_FOS_donor"]
    f=f.loc[mode]
    deletions = pd.read_table(DIAG / "L5_ET_FOS_deletion_fit_flags.tsv")
    stages = pd.read_table(DIAG / "L5_ET_FOS_actual_QL_stages.tsv").set_index("stage")
    flags = set()
    # Check the stored NB deviance at the returned means. A 0.001 tolerance covers
    # edgeR's numerical approximation and has no role in donor inclusion or testing.
    for key, row in deletions.set_index(["mode", "test"]).iterrows():
        analysis, method = key
        original = f.loc[analysis]
        p = original.p if method == "QL" else original.LRT_p
        fc = original.log2FC if method == "QL" else original.LRT_log2FC
        np.testing.assert_allclose([p, fc], [row.p, row.log2FC], rtol=1e-8)
        assert original.n_case == row.n_case and original.n_reference == row.n_reference
        if not np.allclose([row.full_store, row.null_store],
                           [row.full_direct, row.null_direct], atol=1e-3, rtol=0):
            flags.add(key)
    full = stages.loc[["final_full", "final_null"]]
    if not np.allclose(full.stored_deviance, full.ordinary_deviance_at_returned_means,
                       atol=1e-3, rtol=0):
        flags.add(("all", "QL"))
    assert set(deletions["mode"]) == set(mode[1:]) and len(deletions) == 10
    labels=["All donors","Omit GSE190452","Omit HBCC","Omit Hodge","Omit HVS","Omit top-count donor"]
    h=189
    fig=page("C","$\\it{FOS}$ case effects across L5 ET sensitivity analyses",h)
    fig.text(.016,.795,"Analysis",size=8)
    fig.text(.298,.795,"Cases / ref.",ha="center",size=8)
    fig.text(.811,.795,"QL F-test P",ha="center",color=TEAL,size=8)
    fig.text(.941,.795,"NB LRT P",ha="center",color=PURPLE,size=8)
    ax=fig.add_axes([.399,.20,.327,.545])
    ax.axvline(0,color="#A3B1B8",ls="--",lw=.8)
    for j,(analysis,row) in enumerate(f.iterrows()):
        y=5-j
        ql_flagged = (analysis, "QL") in flags
        lrt_flagged = (analysis, "LRT") in flags
        ax.plot([row.log2FC,row.LRT_log2FC],[y,y],lw=1.3,color="#CCD6DA",zorder=1)
        ax.scatter(row.log2FC,y,s=29,facecolor="white" if ql_flagged else TEAL,edgecolor=TEAL,lw=1.2,zorder=3)
        ax.scatter(row.LRT_log2FC,y,s=27,facecolor="white" if lrt_flagged else PURPLE,
                   edgecolor=PURPLE,marker='D',zorder=3)
        yf=.20+(y+.5)*.545/6
        fig.text(.016,yf,labels[j],va="center",size=8.3)
        fig.text(.298,yf,f"{int(row.n_case)} / {int(row.n_reference)}",va="center",ha="center",size=8)
        fig.text(.811,yf,prob(row.p)+(" †" if ql_flagged else ""),va="center",ha="center",size=8,color=TEAL)
        fig.text(.941,yf,prob(row.LRT_p)+(" †" if lrt_flagged else ""),va="center",ha="center",size=8,color=PURPLE)
    ax.set(xlim=(-1.1,3.1),ylim=(-.5,5.5),xticks=[-1,0,1,2,3],yticks=[])
    ax.set_xlabel("Case − reference log$_2$ fold change",fontsize=8.5)
    ax.tick_params(axis="x",labelsize=8,length=2)
    for name in ["top","left","right"]:ax.spines[name].set_visible(False)
    ax.scatter([],[],s=26,c=TEAL,label="QL F-test")
    ax.scatter([],[],s=26,c=PURPLE,marker="D",label="NB LRT")
    ax.legend(ncol=2,frameon=False,loc='lower center',bbox_to_anchor=(.5,1.005),
              fontsize=7.8,handlelength=.9,columnspacing=.9)
    fig.text(.016,.03,"† Stored deviance disagreed with the fitted means. These two QL P values are unreliable.",fontsize=8,color=MUTED)
    render(fig,OUT2/"FigureS2C.pdf")

def matched_panel():
    d=pd.read_table(DIAG/"L5_ET_FOS_NB_numerical_audit.tsv",keep_default_na=False,na_values=[""]).set_index(["dispersion_source","model"])
    rows=[("QL baseline","QL_baseline"),("QL internal likelihood","QL_effective"),("Gene-specific NB","LRT_default")]
    fig=page("D","Independent negative-binomial likelihood checks for $\\it{FOS}$ in L5 ET",138)
    for x,t in [(.017,"Dispersion source"),(.31,"NB dispersion"),(.51,"Full deviance"),(.68,"Null deviance"),(.80,"LR"),(.925,"NB LRT P")]:
        fig.text(x,.66,t,fontsize=8.4,ha="left" if x==.017 else "center")
    for y,(ref,key) in zip([.50,.36,.22],rows):
        q,n=d.loc[(key,"full")],d.loc[(key,"null")]
        for x,t,col in [(.017,ref,INK),(.31,f"{q.dispersion:.3g}",INK),
                        (.51,f"{q.NB_residual_deviance:.2f}",INK),(.68,f"{n.NB_residual_deviance:.2f}",INK),
                        (.80,f"{q.LR:.3f}",INK),(.925,prob(q.LRT_p),PURPLE)]:
            fig.text(x,y,t,fontsize=9,ha="left" if x==.017 else "center",color=col)
    fig.text(.017,.055,"139 donors  ·  Same counts, offsets and case contrast  ·  Two optimizers  ·  Unadjusted NB LRT P values",fontsize=8,color=MUTED)
    render(fig,OUT2/"FigureS2D.pdf")


def four_factor_panel():
    genes=["FOS","FOSB","JUND","JUNB"]
    subtypes=["L2/3 IT","L4 IT","L5 IT","L6 IT","L6 IT Car3","L5 ET","L5/6 NP","L6 CT","L6b"]
    stats=DIAG/"TF36.tsv"
    data=pd.read_table(stats).set_index(["gene","subtype"],verify_integrity=True)
    grid=data.log2FC.unstack().loc[genes,subtypes]
    flagged=set(data.index[data.p.notna() & data.p_verified.isna()])
    assert flagged=={("FOS","L5 ET")} and grid.loc["JUNB"].isna().all() and grid.notna().sum().sum()==27
    valid = data.p_verified.notna()
    bh = false_discovery_control(data.p_verified.fillna(1).to_numpy())
    np.testing.assert_allclose(bh[valid],data.loc[valid,"q_36_verified"],rtol=1e-12)
    assert data.q_36_verified.notna().sum()==26 and not data.q_36_verified.lt(.05).any()
    plt.rcParams.update({"font.family":"Arial","font.weight":"bold","font.size":8,"pdf.fonttype":42})
    fig=plt.figure(figsize=(595/72,147/72))
    ink="#192D3C"
    def label(x,y,t,**kw):
        fig.text(x/595,1-y/147,t,color=ink,va="center",**kw)
    label(9,10,"E",fontsize=12)
    label(29,10,"Candidate TF expression across excitatory subclasses",fontsize=10)
    ax=fig.add_axes([.08,35/147,.906,80/147])
    bound=np.ceil(np.nanmax(np.abs(grid.to_numpy()))*2)/2
    cmap=colors.LinearSegmentedColormap.from_list("case_effect",["#346D99","#A8C6D7","#FCFCF9","#EAB094","#AE4230"],N=511)
    cmap.set_bad("#E1E5E8")
    ax.imshow(grid,cmap=cmap,vmin=-bound,vmax=bound,aspect="auto",interpolation="nearest")
    for i,gene in enumerate(genes):
        for j,st in enumerate(subtypes):
            v=grid.loc[gene,st]
            value="NA" if pd.isna(v) else f"{v:+.2f}".replace("-","−")
            if (gene,st) in flagged:value+="†"
            ax.text(j,i,value,ha="center",va="center",fontsize=8.4,
                    color="white" if abs(v)>bound*.72 else ink)
    ax.set_xticks(range(9),subtypes);ax.xaxis.tick_top();ax.tick_params(length=0,pad=3)
    ax.set_yticks(range(4),genes,fontstyle="italic")
    ax.set_xticks(np.arange(-.5,9,1),minor=True);ax.set_yticks(np.arange(-.5,4,1),minor=True)
    ax.grid(which="minor",color="white",lw=1);ax.tick_params(which="minor",length=0)
    for spine in ax.spines.values():spine.set_visible(False)
    label(47,134,"Case − reference log$_2$FC",fontsize=8)
    cb=fig.add_axes([.30,17/147,.19,6/147]);cb.imshow(np.linspace(-bound,bound,150)[None,:],aspect="auto",cmap=cmap,extent=[-bound,bound,0,1])
    cb.set_yticks([]);cb.set_xticks([-bound,0,bound],[f"−{bound:g}","0",f"+{bound:g}"]);cb.tick_params(labelsize=7,length=0,pad=1)
    for sp in cb.spines.values():sp.set_visible(False)
    label(312,132,"† Fit discrepancy",fontsize=8);label(433,132,"NA  Feature unavailable",fontsize=8)
    render(fig,OUT2/"FigureS2E.pdf")

def draw(archive,panels):
    global TABLES,DIAG,OUT2
    TABLES=archive/"results/FigureS2"
    DIAG=TABLES/"four_factors"
    OUT2=archive/"figures/FigureS2/panels"
    OUT2.mkdir(parents=True,exist_ok=True)
    if "S2C" in panels: diagnostic_panel()
    if "S2D" in panels: matched_panel()
    if "S2E" in panels: four_factor_panel()
