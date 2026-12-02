"""Draw one connected four-TF network using full-nucleus differential targets."""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from matplotlib.patches import FancyBboxPatch
import numpy as np
import pandas as pd


from locations import OUTPUT as HERE, RESULTS
from locations import FROZEN_NETWORK
EDGES = FROZEN_NETWORK / "TF_clock_edges_complete.tsv.gz"
COLORS = {"FOS": "#008B82", "FOSB": "#3464C5", "JUND": "#A83C84", "JUNB": "#AD620C"}
FOLLOWUP = "DOC2A"
INK = "#1B303B"


def collect_edges():
    hits = pd.read_table(RESULTS / "Figure2_network_hit_membership.tsv.gz")
    hits = hits.loc[hits.cell_type.eq("Excitatory_Neurons") & hits.contrast.eq("coef") & hits.TF.isin(COLORS)].copy()
    network = pd.read_table(EDGES, usecols=["cell_type", "TF", "target", "weight"]).rename(columns={"target": "gene"})
    hits = hits.merge(network, on=["cell_type", "TF", "gene"], how="left", validate="one_to_one")
    if not np.isfinite(hits.weight).all():
        raise ValueError("Every all-nucleus disease-associated edge needs a finite original regulon weight.")

    de = pd.read_table(RESULTS / "Figure2_all_fixed_genes.tsv.gz")
    de = de.loc[de.family.eq("clock") & de.cell_type.eq("Excitatory_Neurons"),
                ["gene", "coef_GSE190452", "coef_Hodge", "q_family_GSE190452", "q_family_Hodge", "coef_rep"]]
    hits = hits.merge(de, on="gene", how="left", validate="many_to_one")
    assert hits.coef_rep.eq(True).all()
    assert hits[["q_family_GSE190452", "q_family_Hodge"]].lt(.05).all().all()
    assert (np.sign(hits.coef_GSE190452) == np.sign(hits.coef_Hodge)).all()

    hits = hits.sort_values(["TF", "weight", "gene"], ascending=[True, False, True])
    # The fixed pySCENIC regulon's gene2weight retains weights from the
    # GRNBoost2 network after motif pruning. Rank only within one TF.
    hits["rank_within_TF_hits"] = hits.groupby("TF").cumcount() + 1
    hits["n_candidate_TFs_linked_to_gene"] = hits.groupby("gene").TF.transform("nunique")
    hits["fractional_rank"] = hits.rank_within_TF_hits / hits.groupby("TF").gene.transform("size")
    exclusive = hits.loc[hits.n_candidate_TFs_linked_to_gene.eq(1)].groupby("TF", sort=False).first().gene
    shared = hits.loc[hits.n_candidate_TFs_linked_to_gene.eq(4)].groupby("gene", as_index=False).fractional_rank.mean()
    shared = shared.rename(columns={"fractional_rank": "mean_rank_fraction_across_four"})
    shared = shared.sort_values(["mean_rank_fraction_across_four", "gene"], kind="stable")
    hits = hits.merge(shared, how="left", on="gene", validate="many_to_one")
    hits["display_rule"] = np.select(
        [hits.gene.isin(exclusive), hits.gene.eq(shared.iloc[0].gene), hits.gene.eq(FOLLOWUP)],
        ["highest_weight_exclusive_within_four", "best_mean_fractional_rank_on_all_four", "prespecified_followup"],
        default="",
    )
    hits["displayed"] = hits.display_rule.ne("")
    return hits


WIDTH, HEIGHT = 224, 228
# The three TFs sharing DOC2A lie along the center spine. JUNB can join DPP7 at left.
NODES = {
    "DPP7": (40, 114), "DOC2A": (191, 114),
    "FOS": (110, 58), "FOSB": (110, 114), "JUND": (110, 170), "JUNB": (35, 171),
    "PRKCSH": (110, 32), "DVL3": (110, 86), "FAIM2": (110, 197), "RASAL1": (35, 197),
}


def node(ax, x, y, width, height, fill, border, linewidth=0.8):
    ax.add_patch(FancyBboxPatch((x-width/2, y-height/2), width, height,
                                boxstyle=f"round,pad=0,rounding_size={height/2}",
                                facecolor=fill, edgecolor=border, linewidth=linewidth, zorder=3))


def draw_panel(hits):
    edges = hits.loc[hits.displayed]
    assert len(edges) == 11 and not edges.duplicated(["TF", "gene"]).any()
    assert set(edges.TF) | set(edges.gene) == set(NODES)
    assert set(edges.loc[edges.gene.eq("DOC2A"), "TF"]) == {"FOS", "FOSB", "JUND"}
    assert set(edges.loc[edges.gene.eq("DPP7"), "TF"]) == set(COLORS)
    plt.rcParams.update({"font.family":"Arial", "font.weight":"bold", "pdf.fonttype":42})
    fig = plt.figure(figsize=(WIDTH/72, HEIGHT/72))
    ax = fig.add_axes([0,0,1,1], xlim=(0,WIDTH), ylim=(HEIGHT,0))
    ax.set_axis_off()
    ax.text(3, 10, "G", ha="left", va="center", size=12, color=INK)
    ax.text(19, 10, "Predicted TF–clock target network", ha="left", va="center", size=9.4, color=INK)
    for edge in edges.itertuples(index=False):
        tx, ty = NODES[edge.TF]
        gx, gy = NODES[edge.gene]
        col = [0.15 + 0.85 * v for v in to_rgb(COLORS[edge.TF])]
        ax.plot([tx, gx], [ty, gy], color=col, lw=1.6, solid_capstyle="round", zorder=1)
    for name, (x, y) in NODES.items():
        is_tf = name in COLORS
        width = 33 if is_tf else max(35, len(name)*5.0 + 9)
        node(ax, x, y, width, 15, COLORS.get(name, "#FAFCFC"), "none" if is_tf else "#8CA1AA")
        ax.text(x, y, name, ha="center", va="center", fontsize=8.9, fontstyle="italic",
                color="white" if is_tf else INK, fontweight="bold" if is_tf or name=="DOC2A" else "normal",
                zorder=4)
    for x, width, fill, border, label in [
        (72, 10, "#466575", "#466575", "TF"), (112, 10, "#FAFCFC", "#8CA1AA", "Clock target")]:
        node(ax,x,219,width,6.5,fill,border)
        ax.text(x+8, 219, label, ha="left", va="center", fontsize=7, color="#465E6F")
    output = HERE/"panels"
    output.mkdir(exist_ok=True)
    fig.savefig(output/"G_network.pdf", facecolor="white")
    fig.savefig(output/"G_network.png", dpi=170, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    edges = collect_edges()
    assert (len(edges), edges.gene.nunique(), edges.displayed.sum()) == (256, 121, 11)
    selected = edges.loc[edges.displayed]
    assert selected.gene.nunique() == 6
    assert selected.TF.nunique() == 4
    # Every TF connects to the chosen four-way-shared target, making the graph connected.
    assert selected.groupby("gene").TF.nunique().max() == 4
    assert set(selected.loc[selected.gene.eq(FOLLOWUP), "TF"]) == {"FOS", "FOSB", "JUND"}
    assert (selected.gene.isin(edges.gene)).all()
    source = HERE / "source_data"
    source.mkdir(exist_ok=True)
    edges.to_csv(source / "G_all_four_TF_edges.tsv", sep="\t", index=False)
    edges.loc[edges.displayed].to_csv(source / "G_displayed_edges.tsv", sep="\t", index=False)
    draw_panel(edges)
