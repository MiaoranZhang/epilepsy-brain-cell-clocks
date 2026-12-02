"""Draw Figure 3E–G directly from archived numerical donor results."""
import numpy as np
import pandas as pd
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Rectangle
from scipy.stats import false_discovery_control

TF = ["FOS","FOSB","JUND","JUNB"]
ST = ["L2/3 IT","L4 IT","L5 IT","L6 IT","L6 IT Car3","L5 ET","L5/6 NP","L6 CT","L6b"]
MODELS = ["all","omit_GSE190452","omit_Hodge","omit_HVS","omit_HBCC","age_by_cohort"]
THREE = [("DOC2A","L4 IT"),("DOC2A","L5 IT"),("RASAL1","L4 IT")]

INK, LIGHT, GREY = "#192D3C","#E8EDEF","#526674"
TEAL, BLUE, ORANGE = "#007D80","#4A83A5","#D76B48"
TF_COL = {"FOS":"#008B82","FOSB":"#3464C5","JUND":"#A83C84","JUNB":"#AD620C"}
QCOL = ["#A9D4D3","#3A9A9C","#065D65"]
DIV=LinearSegmentedColormap.from_list("case_effect",["#407AA6","#AAC8D9","#F8F9F7","#EDB59F","#B94E37"],N=511)
plt.rcParams.update({"font.family":"Arial","font.size":7.4,"font.weight":"bold","text.color":INK,
                     "axes.labelweight":"bold","axes.labelcolor":INK,"axes.edgecolor":INK,
                     "xtick.color":INK,"ytick.color":INK,"pdf.fonttype":42,"savefig.facecolor":"white"})


def canvas(w,h,letter,title):
    fig=plt.figure(figsize=(w/72,h/72),facecolor="white")
    ax=fig.add_axes([0,0,1,1],xlim=(0,w),ylim=(h,0)); ax.set_axis_off()
    label(ax,4,9,letter,12)
    label(ax,21,9,title,9.6)
    return fig,ax


def label(ax,x,y,t,size=7.4,**opts):
    style={"ha":"left","va":"center","fontsize":size}
    style.update(opts)
    return ax.text(x,y,t,**style)


def tile(ax,x,y,w,h,fill,edge="none",lw=.5):
    return ax.add_patch(Rectangle((x,y),w,h,facecolor=fill,edgecolor=edge,linewidth=lw))


def save(fig,letter):
    path = OUT / f"Figure3{letter}.pdf"
    fig.savefig(path,facecolor="white",metadata={"Title":f"Figure 3{letter}"})
    fig.savefig(path.with_suffix(".png"),dpi=320,facecolor="white")
    plt.close(fig)


def draw_target_heatmap(cls):
    fig,ax=canvas(580,230,"E","Predicted clock targets across excitatory subclasses")
    label(ax,21,22,"121 targets  ·  110 estimable  ·  32 in the primary screen",7.5,color=GREY)
    genes=cls[cls.gene.isin(cls.loc[cls.q_joint.lt(.05),"gene"])].drop_duplicates("gene").sort_values(
        ["n_TFs",*TF,"gene"],ascending=[False,False,False,False,False,True])
    data=cls.set_index(["subtype","gene"])
    x0,dx,y0,dy=62,15.95,74,10.25
    norm=Normalize(-1.5,1.5)
    for i,tf in enumerate(TF):
        ypos=32.5+i*9
        label(ax,x0-4,ypos,tf,7.8,ha="right",color=TF_COL[tf],fontstyle="italic")
    for j,g in enumerate(genes.itertuples(index=False)):
        x=x0+j*dx
        for i,tf in enumerate(TF):
            ypos=32.5+i*9
            tile(ax,x+.75,ypos-3.2,dx-1.5,6.4,TF_COL[tf] if getattr(g,tf) else "#F1F4F4")
        for i,st in enumerate(ST):
            row=data.loc[(st,g.gene)]
            y=y0+dy*i
            tile(ax,x+.22,y+.22,dx-.44,dy-.44,DIV(norm(row.log2FC)))
            if row.primary_fit_audit.startswith("FAIL"):
                ax.scatter(x+dx/2,y+dy/2,s=26,marker="x",color="#832556",linewidths=1.4)
            elif row.q_joint<.05:
                col="white" if abs(row.log2FC)>1.12 else INK
                ax.scatter(x+dx/2,y+dy/2,s=5.4,color=col,linewidths=0)
            if pd.notna(row.robust) and bool(row.robust):
                tile(ax,x+.95,y+.65,dx-1.9,dy-1.3,"none",TEAL,1.45)
        label(ax,x+dx*.6,y0+9*dy+2.5,g.gene,7.3,ha="right",va="top",rotation=58,rotation_mode="anchor",
              fontstyle="italic",fontweight="bold" if g.gene in ["DOC2A","RASAL1"] else "normal",color=TEAL if g.gene in ["DOC2A","RASAL1"] else INK)
    for i,st in enumerate(ST):
        label(ax,x0-4,y0+dy*(i+.5),st,7.5,ha="right")
    label(ax,14,217,"log$_2$FC",7.6)
    ax.imshow(np.linspace(-1.5,1.5,240)[None,:],extent=(45,116,218.7,213.5),origin="upper",aspect="auto",cmap=DIV,norm=norm)
    for px,v in [(45,"−1.5"),(80.5,"0"),(116,"+1.5")]:label(ax,px,225,v,6.8,ha="center",color=GREY)
    ax.scatter(136,217,s=7.5,c=INK,linewidths=0);label(ax,142,217,"Primary BH q < 0.05",7.5)
    ax.scatter(258,217,s=24,marker="x",color="#832556",linewidths=1.3)
    label(ax,266,217,"Fit discrepancy",7.5)
    tile(ax,348,213,10,8,"none",TEAL,1.35)
    label(ax,364,217,"Six models: same sign and BH q < 0.05",7.5)
    save(fig,"E")


def draw_donor_expression(d):
    w,h=286,166
    fig,frame=canvas(w,h,"F","Donor expression of retained targets")
    for x,name,col in [(39,"Reference (142)",BLUE),(147,"Epilepsy (60)",ORANGE)]:
        frame.scatter(x,24,s=17,color=col,linewidths=0);label(frame,x+6,24,name,7.5)
    rng=np.random.default_rng(20261126)
    for j,(gene,subtype) in enumerate(THREE):
        x=31+j*84.1
        label(frame,x+33,40,gene,8.6,ha="center",fontstyle="italic")
        label(frame,x+33,50,subtype,7.7,ha="center",color=GREY)
        ax=fig.add_axes([x/w,20/h,67/w,89/h])
        subset=d[d.gene.eq(gene)&d.subtype.eq(subtype)]
        for n,col in [(0,BLUE),(1,ORANGE)]:
            vals=subset.loc[subset.case.eq(n),"log2_CPM_TMM"].to_numpy()
            parts=ax.violinplot(vals,positions=[n],widths=.83,showextrema=False,points=120)
            for b in parts["bodies"]:
                b.set_facecolor(col);b.set_edgecolor(col);b.set_alpha(.23);b.set_linewidth(.8)
            ax.scatter(n+rng.uniform(-.205,.205,len(vals)),vals,s=4.2,color=col,alpha=.52,linewidth=0)
            ax.hlines(np.median(vals),n-.245,n+.245,color=INK,lw=1.4)
        ax.set(xticks=[],xlim=(-.55,1.55),yticks=[-3,0,3,6,9],ylim=(-3.8,9))
        if j==0:
            ax.set_ylabel("Donor TMM log$_2$ CPM",fontsize=7.7,labelpad=2)
            ax.tick_params(axis="y",length=2.2,width=.7,pad=1.5,labelsize=7)
        else:ax.tick_params(axis="y",left=False,labelleft=False)
        for k in ["right","top"]:ax.spines[k].set_visible(False)
        ax.spines["left"].set_visible(j==0);ax.spines["bottom"].set_linewidth(.7)
    label(frame,145,158,"Points show donors and lines mark medians.",7.2,ha="center",color=GREY)
    save(fig,"F")


def draw_six_models(fits):
    w,h=288,166;fig,ax=canvas(w,h,"G","Effects across six donor models")
    left,width=77.5,63.5;gap=3.5
    for j,(gene,subtype) in enumerate(THREE):
        x=left+j*(width+gap)
        label(ax,x+width/2,28,gene,8.6,ha="center",fontstyle="italic")
        label(ax,x+width/2,39,subtype,7.6,ha="center",color=GREY)
        tab=fits[(fits.gene==gene)&(fits.subtype==subtype)].set_index("model")
        gx=lambda value:x+value/1.60*(width-4)
        for val in [0,.75,1.5]:
            ax.plot([gx(val),gx(val)],[47,123],color=LIGHT,lw=.65,zorder=0)
            label(ax,gx(val),130,("0" if val==0 else str(val).replace("0.",".")),6.8,ha="center",color=GREY)
        for i,m in enumerate(MODELS):
            y=52+13*i
            value=tab.loc[m,"log2FC"];q=tab.loc[m,"q_joint"]
            shade=QCOL[2 if q<.001 else 1 if q<.01 else 0]
            ax.plot([gx(0),gx(value)],[y,y],color="#CBDADB",lw=1.2,zorder=1)
            ax.scatter(gx(value),y,s=31,facecolor=shade,edgecolor="#265C61",linewidth=.42,zorder=2)
    for i,name in enumerate(["Full","Omit GSE190452","Omit Hodge","Omit HVS","Omit HBCC","Age × cohort"]):
        label(ax,left-6,52+13*i,name,7.3,ha="right")
    label(ax,176,140,"Adjusted log$_2$FC",7.5,ha="center")
    label(ax,7,156,"BH q",7.4)
    for x,col,lab in [(41,QCOL[2],"<0.001"),(97,QCOL[1],"0.001–<0.01"),(182,QCOL[0],"0.01–<0.05")]:
        ax.scatter(x,156,s=22,c=col,edgecolors="#265C61",linewidth=.45);label(ax,x+6,156,lab,7.3)
    save(fig,"G")


def draw(archive, panels):
    global OUT
    OUT=archive/"figures/Figure3/panels"
    OUT.mkdir(parents=True,exist_ok=True)
    tables=archive/"results/Figure3/four_network_targets"
    if "3F" in panels:
        donors=pd.read_table(tables/"G_donor_expression.tsv")
        assert not donors.duplicated(["sample","gene","subtype"]).any()
        for (gene,subtype), subset in donors.groupby(["gene","subtype"]):
            assert (gene,subtype) in THREE and subset.case.value_counts().to_dict()=={0:142,1:60}
        assert len(donors)==202*3
        draw_donor_expression(donors)
    if not set(panels).intersection(("3E","3G")):
        return
    # Independently recalculate the published BH family for each clock-gene model.
    full=pd.read_table(archive/"results/Figure3/all_models/expression.tsv.gz")
    full=full[full.family.eq("clock")]
    assert set(full.model)==set(MODELS)
    for model,frame in full.groupby("model"):
        assert len(frame)==3922*9
        recalculated=false_discovery_control(frame.p.fillna(1).to_numpy())
        valid=frame.p.notna()
        np.testing.assert_allclose(recalculated[valid],frame.loc[valid,"q_joint"],rtol=1e-10,atol=1e-150)
    if "3E" in panels:
        primary=pd.read_table(tables/"targets_all_primary.tsv")
        assert not primary.duplicated(["gene","subtype"]).any()
        assert len(primary)==121*9 and primary.loc[primary.estimable,"gene"].nunique()==110
        assert primary.loc[primary.q_joint.lt(.05),"gene"].nunique()==32
        retained=primary.loc[primary.robust.eq(True),["gene","subtype"]]
        assert set(retained.itertuples(index=False,name=None))==set(THREE)
        verify_plot_table(primary,full)
        draw_target_heatmap(primary)
    if "3G" in panels:
        fits=pd.read_table(tables/"H_three_pairs_six_models.tsv")
        assert len(fits)==18 and set(fits.model)==set(MODELS)
        assert fits.q_joint.lt(.05).all() and fits.log2FC.gt(0).all()
        verify_plot_table(fits,full)
        draw_six_models(fits)


def verify_plot_table(rows,model_results):
    keys=["gene","subtype","model"]
    paired=rows.merge(model_results,on=keys,suffixes=("_plot","_source"),validate="one_to_one")
    assert len(paired)==len(rows)
    for key in ("p","q_joint","log2FC"):
        np.testing.assert_allclose(paired[key+"_plot"],paired[key+"_source"],equal_nan=True,rtol=1e-10,atol=1e-150)
