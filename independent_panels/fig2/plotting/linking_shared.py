"""Build Figure 2F from the all-nuclei excitatory-neuron results."""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd


from locations import OUTPUT as HERE, RESULTS, FROZEN_NETWORK
PANELS = HERE / "panels"
INK = "#1B303B"
SECONDARY = "#465E6F"
TEAL = "#008A87"
plt.rcParams.update({
    "font.family": "Arial",
    "font.weight": "bold",
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
    "axes.unicode_minus": True,
    "savefig.facecolor": "white",
})


def canvas(width, height):
    """One data unit is one physical point. The vertical origin is the top."""
    fig = plt.figure(figsize=(width / 72, height / 72))
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, width), ylim=(height, 0))
    ax.set_axis_off()
    return fig, ax


def label(ax, x, y, s, size=8, **kwargs):
    opts = dict(ha="center", va="center", color=INK, fontsize=size)
    opts.update(kwargs)
    return ax.text(x, y, s, **opts)


def heading(ax, letter, title):
    label(ax, 3, 10, letter, 12, ha="left")
    label(ax, 19, 10, title, 9.5, ha="left")


TF_COLORS = {"FOS": "#008B82", "FOSB": "#3464C5", "JUND": "#A83C84", "JUNB": "#AD620C"}


def four_tf_data():
    tfs = list(TF_COLORS)
    genes = pd.read_table(RESULTS / "Figure2_all_fixed_genes.tsv.gz")
    genes = genes.query("cell_type == 'Excitatory_Neurons' and family == 'clock'").set_index("gene")
    coef_cols = ["coef_GSE190452", "coef_Hodge"]
    qcols = ["q_family_GSE190452", "q_family_Hodge"]
    positive_or_negative_same = genes.coef_GSE190452.mul(genes.coef_Hodge).gt(0)
    concordant = genes[qcols].lt(.05).all(axis=1) & positive_or_negative_same
    assert genes.index.is_unique and concordant.eq(genes.coef_rep).all()
    genes = genes.loc[concordant, [*coef_cols, *qcols]]

    net_source = FROZEN_NETWORK / "TF_clock_edges_complete.tsv.gz"
    net = pd.read_table(net_source, usecols=["cell_type", "TF", "target"])
    net = net.loc[net.cell_type.eq("Excitatory_Neurons") & net.TF.isin(tfs) & net.target.isin(genes.index)]
    hits = pd.read_table(RESULTS / "Figure2_network_hit_membership.tsv.gz")
    hits = hits.loc[hits.cell_type.eq("Excitatory_Neurons") & hits.contrast.eq("coef") & hits.TF.isin(tfs)]
    assert not net.duplicated(["TF", "target"]).any() and not hits.duplicated(["TF", "gene"]).any()
    assert set(zip(net.TF, net.target)) == set(zip(hits.TF, hits.gene))

    membership = pd.crosstab(hits.gene, hits.TF)[tfs].astype(bool)
    regulators = pd.read_table(HERE / "tables" / "72_TF_main_enrichment.tsv").set_index("TF")
    assert set(regulators.query("candidate and main_q < 0.05").index) == set(tfs)
    assert membership.sum().eq(regulators.loc[tfs, "hits"]).all()
    union = membership.join(genes, validate="one_to_one")
    union["n_TFs"] = membership.sum(axis=1)
    union["combination"] = membership.apply(lambda r: "|".join(r.index[r]), axis=1)
    shared = union.loc[union.n_TFs.eq(len(tfs))].copy()
    shared["mean_coefficient"] = shared[coef_cols].mean(axis=1)
    shared = shared.reset_index().sort_values(["mean_coefficient", "gene"]).set_index("gene")
    groups = union.groupby(["combination", *tfs, "n_TFs"], as_index=False).size()
    groups = groups.rename(columns={"size": "exclusive_count"}).sort_values(
        ["exclusive_count", "n_TFs", "combination"], ascending=[False, False, True]
    )
    assert len(union) == 121 and len(shared) == 22 and len(groups) == 14
    assert "DOC2A" in union.index and "DOC2A" not in shared.index
    assert groups.exclusive_count.sum() == len(union)
    source = HERE / "source_data"
    source.mkdir(exist_ok=True)
    union.to_csv(source / "F_four_TF_union_membership.tsv", sep="\t")
    shared.to_csv(source / "F_shared_membership.tsv", sep="\t")
    groups.to_csv(source / "F_four_TF_intersection_counts.tsv", sep="\t", index=False)
    return groups, shared


def plot_shared():
    groups, shared = four_tf_data()
    genes = shared.reset_index()
    assert len(groups) == 14 and groups.exclusive_count.sum() == 121
    assert len(genes) == 22 and genes.gene.is_unique and genes[list(TF_COLORS)].all().all()
    width, height = 340, 224
    fig, ax = canvas(width, height)
    heading(ax, "F", "Shared disease-associated clock targets")
    label(ax, 3, 27, "121 distinct targets", 8.5, ha="left")
    xpos = np.linspace(47, 329, len(groups))
    baseline = 68
    row_y = np.array([76, 85.4, 94.8, 104.2])
    for (tf, color), y in zip(TF_COLORS.items(), row_y):
        label(ax, 3, y, tf, 8, ha="left", color=color, fontstyle="italic", fontweight="normal")
    ax.plot([xpos.min()-6.5, xpos.max()+6.5], [baseline]*2, color="#A9B9C1", lw=.55)
    for x, row in zip(xpos, groups.itertuples()):
        count = row.exclusive_count
        membership = [getattr(row, tf) for tf in TF_COLORS]
        bar_height = 26 * count / groups.exclusive_count.max()
        color = TEAL if all(membership) else "#849AA8"
        ax.add_patch(Rectangle((x-5.7, baseline-bar_height), 11.4, bar_height, fc=color, ec="none"))
        label(ax, x, baseline-bar_height-4.7, str(count), 7.1, color=TEAL if all(membership) else INK)
        present = row_y[membership]
        if len(present) > 1:
            ax.plot([x]*2, [present.min(), present.max()], color="#66818D", lw=1.05)
        for y, active, color in zip(row_y, membership, TF_COLORS.values()):
            ax.scatter(x, y, s=17 if active else 6.5, color=color if active else "#DEE5E8",
                       edgecolors="none", zorder=3)

    label(ax, 3, 124, "22 targets shared by all four TFs", 8.5, ha="left", color=TEAL)
    cols = ["coef_GSE190452","coef_Hodge"]
    assert (genes[cols] > 0).all().all()
    vmax = np.ceil(genes[cols].to_numpy().max()*10)/10
    norm = Normalize(0, vmax)
    cmap = LinearSegmentedColormap.from_list("positive_effect",
            ["#FFF5E7", "#FAC894", "#F18B51", "#D25336", "#9B293D"])
    left, right, top, rh = 47, 336, 138, 11.8
    cw = (right-left) / len(genes)
    for i, (cohort,col) in enumerate(zip(["GSE190452","Hodge"],cols)):
        y = top + i*rh
        label(ax, left-3, y+rh/2, cohort, 7.3, ha="right")
        for j, value in enumerate(genes[col]):
            ax.add_patch(Rectangle((left+j*cw, y), cw, rh, fc=cmap(norm(value)), ec="white", lw=.5))
    for j, gene in enumerate(genes.gene):
        label(ax, left+(j+.52)*cw, top+2*rh+2.4, gene, 7.4, fontstyle="italic",
              fontweight="normal", ha="right", rotation=62, rotation_mode="anchor")
    label(ax, 69, 212, "MAST case coefficient", 7.5, ha="left")
    ax.imshow(np.linspace(0,vmax,256)[None,:], aspect="auto", cmap=cmap, norm=norm,
              extent=(170,234,215.1,208.9), interpolation="bilinear")
    label(ax, 166, 212, "0", 7, ha="right")
    label(ax, 238, 212, f"+{vmax:.1f}", 7, ha="left")
    dest = HERE / "panels"
    dest.mkdir(parents=True, exist_ok=True)
    fig.savefig(dest / "F_shared.pdf")
    fig.savefig(dest / "F_shared.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    PANELS.mkdir(exist_ok=True)
    plot_shared()
