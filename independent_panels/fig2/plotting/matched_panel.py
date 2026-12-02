"""Fit the primary matched enrichment and draw Figure 2D for the linked TFs."""
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import colors
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control


from locations import OUTPUT as HERE, RESULTS
from locations import FROZEN_NETWORK
from locations import REPO

sys.path.insert(0, str(REPO))
from figure2.target_enrichment.matched import COV, conditional, strata
from figure2.target_enrichment.stratum_audit import margin_table

CELL = "Excitatory_Neurons"
COHORTS = ("GSE190452", "Hodge")
INK = "#192D3C"
MUTED = "#526874"
TF_COLORS = {"FOS": "#008B82", "FOSB": "#3464C5", "JUND": "#A83C84", "JUNB": "#AD620C"}
FILL = colors.LinearSegmentedColormap.from_list("matched_q", ["#D9E5E8", "#A1D6D1", "#38AEA6", "#007E80", "#034855"])
NORM = colors.Normalize(0, 3)
AREA_PER_HIT = 1.06
plt.rcParams.update({"font.family":"Arial", "font.weight":"bold", "axes.labelweight":"bold",
                     "font.size":7.8, "text.color":INK, "axes.labelcolor":INK, "axes.edgecolor":INK,
                     "xtick.color":INK, "ytick.color":INK, "pdf.fonttype":42, "svg.fonttype":"none"})


def primary_enrichment():
    fixed = pd.read_table(RESULTS / "Figure2_all_fixed_genes.tsv.gz")
    fixed = fixed.loc[fixed.cell_type.eq(CELL)]
    tf_de = fixed.loc[fixed.family.eq("TF")].set_index("gene").coef_rep
    clock = fixed.loc[fixed.family.eq("clock")].dropna(
        subset=[f"{key}_{cohort}" for key in ["q_family", "coef"] for cohort in COHORTS])
    universe = clock.set_index("gene")[["coef_rep"]].rename(columns={"coef_rep":"hit"})
    for cohort in COHORTS:
        control = pd.read_table(RESULTS / f"control_{cohort}_{CELL}.tsv", usecols=["gene","mean_log1p","detection"])
        universe = universe.join(control.set_index("gene").add_suffix("_"+cohort), how="inner",validate="one_to_one")
    edges = pd.read_table(FROZEN_NETWORK / "TF_clock_edges_complete.tsv.gz", usecols=["cell_type","TF","target"])
    edges = edges.loc[edges.cell_type.eq(CELL), ["TF","target"]].drop_duplicates()
    networks = pd.read_table(FROZEN_NETWORK / "TF_evidence_complete.tsv",usecols=["cell_type","TF","n_clock_targets"])
    networks = networks.loc[networks.cell_type.eq(CELL)].set_index("TF")
    degree = edges.groupby("target").TF.nunique().rename("in_degree")
    universe = universe.join(degree, how="inner",validate="one_to_one").sort_index()
    assert networks.index.is_unique and len(networks) == 72 and len(universe) == 1445
    assert np.isfinite(universe[COV]).all().all()
    # Match the original primary analysis: exact target in-degree, leaf limit 24.
    # Compute strata once; exclude the TF itself when testing each network.
    universe["main"] = strata(universe, 24, use_degree=True)
    stats = []
    margins = []
    for tf, size in networks.n_clock_targets.items():
        targets = edges.loc[edges.TF.eq(tf), "target"]
        assert len(targets) == size
        pool = universe.drop(index=tf, errors="ignore")
        mask = pool.index.isin(targets)
        hits = int((mask & pool.hit).sum())
        expected, p_value, _ = conditional(pool, mask, "main")
        if tf in TF_COLORS:
            by_stratum = margin_table(pool, mask, tf)
            assert by_stratum.observed.sum() == hits
            assert np.isclose(by_stratum.expected.sum(), expected)
            margins.append(by_stratum)
        stats.append({"TF":tf, "candidate":bool(tf_de.get(tf,False) and hits>0), "hits":hits,
                      "tested":int(mask.sum()), "main_expected":expected,
                      "fold":hits/expected if expected else np.nan, "main_p":p_value})
    all_tf = pd.DataFrame(stats)
    all_tf["main_q"] = false_discovery_control(all_tf.main_p.to_numpy(), method="bh")
    all_tf = all_tf.sort_values(["main_q","main_p","TF"])
    linked = all_tf.loc[all_tf.candidate].drop(columns="candidate")
    assert len(linked) == 11 and set(linked.loc[linked.main_q.lt(.05),"TF"]) == set(TF_COLORS)
    out = HERE / "tables"
    out.mkdir(exist_ok=True)
    pd.concat(margins, ignore_index=True).to_csv(out / "D_stratum_counts.tsv", sep="\t", index=False)
    all_tf.to_csv(out / "72_TF_main_enrichment.tsv", sep="\t", index=False)
    linked.to_csv(out / "11_linked_TF_enrichment.tsv", sep="\t", index=False)
    return linked.reset_index(drop=True)


def draw(records):
    width, height = 361, 197
    fig = plt.figure(figsize=(width/72,height/72))
    def label(x,y,value,**kw):
        fig.text(x/width, 1-y/height, value, va="center", **kw)
    def axes(x,y,w,h):
        return fig.add_axes([x/width, 1-(y+h)/height, w/width, h/height])
    label(3,9,"D",fontsize=12)
    label(19,9,"Matched enrichment of clock targets",fontsize=9.6)
    label(271,23,"Observed",ha="center",color=MUTED,fontsize=7.6)
    label(329,23,"Expected",ha="center",color=MUTED,fontsize=7.6)
    ax = axes(52,31,172,120)
    y = np.arange(len(records))
    ax.axvline(1,ls=(0,(2,2)),lw=.8,color="#738A94",zorder=1)
    ax.scatter(records.fold,y,s=AREA_PER_HIT*records.hits,c=-np.log10(records.main_q),
               cmap=FILL,norm=NORM,edgecolor="#537A7F",lw=.6,zorder=2)
    ax.set(xlim=(.48,2.82), xticks=[.5,1,1.5,2,2.5], ylim=(len(y)-.45,-.55))
    ax.set_yticks(y,records.TF,fontsize=8.1,fontstyle="italic")
    for tick in ax.get_yticklabels():
        tick.set_color(TF_COLORS.get(tick.get_text(), INK))
    ax.tick_params(axis="y",length=0,pad=4)
    ax.tick_params(axis="x",length=2.5,width=.7,labelsize=7.2,pad=1.8)
    ax.spines[["top","right","left"]].set_visible(False)
    ax.set_xlabel("Observed / expected",fontsize=7.9,labelpad=2)
    for row in records.itertuples():
        yy = 31 + 120*(row.Index + .55)/(len(records)+.1)
        label(271,yy,str(row.hits),ha="center",fontsize=8)
        label(329,yy,f"{row.main_expected:.2f}",ha="center",fontsize=8)
    label(6,183,"Hits",fontsize=7.2)
    for x,n in [(30,5),(60,50),(96,100)]:
        fig.add_artist(Line2D([x/width],[1-183/height],marker="o",markersize=np.sqrt(AREA_PER_HIT*n),
                              color="none",markerfacecolor="#68B7B3",markeredgecolor="#527B7D",
                              markeredgewidth=.55,transform=fig.transFigure))
        label(x+7.5,183,str(n),fontsize=7)
    label(169,181.2,"BH q",fontsize=7.3)
    cbax = axes(199,178,143,5.2)
    bar = fig.colorbar(plt.cm.ScalarMappable(norm=NORM,cmap=FILL),cax=cbax,orientation="horizontal")
    bar.set_ticks([0,-np.log10(.05),2,3], labels=["1","0.05","0.01","0.001"])
    bar.ax.tick_params(labelsize=6.8,width=.55,length=2,pad=1.2)
    bar.outline.set_linewidth(.5)
    bar.outline.set_edgecolor("#7B999C")
    out = HERE / "panels"
    out.mkdir(exist_ok=True)
    fig.savefig(out / "D_matched_enrichment.pdf",facecolor="white",dpi=400)
    plt.close(fig)


if __name__ == "__main__":
    draw(primary_enrichment())
