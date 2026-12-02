"""Draw panel A from full-nuclei clock-gene coefficients."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd


from locations import OUTPUT as HERE, RESULTS
PANELS = HERE / "panels"
INK = "#192D3C"

plt.rcParams.update({"font.family": "Arial", "font.size": 7.6, "font.weight": "bold",
    "axes.labelweight": "bold", "text.color": INK, "axes.labelcolor": INK,
    "xtick.color": INK, "ytick.color": INK, "axes.edgecolor": INK,
    "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.85,
    "xtick.major.size": 2.8, "ytick.major.size": 2.8,
    "xtick.major.width": .65, "ytick.major.width": .65,
    "pdf.fonttype": 42, "svg.fonttype": "none"})


def table(name):
    return pd.read_csv(RESULTS / name, sep="\t")


def page(width, height, letter, title):
    fig = plt.figure(figsize=(width/72, height/72), facecolor="white")
    fig.text(3/width, 1-2.5/height, letter, va="top", fontsize=12, weight="bold")
    fig.text(19/width, 1-3.6/height, title, va="top", fontsize=9.4, weight="bold")
    return fig


def save(fig, filename):
    fig.savefig(PANELS / filename, facecolor="white", dpi=450)
    plt.close(fig)


def plot_genes():
    fixed = table("Figure2_all_fixed_genes.tsv.gz")
    ex = fixed.query("cell_type == 'Excitatory_Neurons' and family == 'clock'").dropna(
        subset=["coef_GSE190452", "coef_Hodge", "q_family_GSE190452", "q_family_Hodge"]).copy()
    repeated = ex.coef_rep
    assert len(ex) == 2760 and repeated.sum() == 559
    fig = page(273, 177, "A", "Clock genes across cohorts")
    ax = fig.add_axes([.148, .188, .813, .622])
    for val, col, size in [(False, "#C5CDD2", 3.4), (True, "#008D83", 4.2)]:
        subset = ex[repeated == val]
        ax.scatter(subset.coef_GSE190452, subset.coef_Hodge, s=size,
                   c=col, alpha=.76, linewidth=0, rasterized=True, zorder=2+int(val))
    ax.axvline(0, lw=.6, color="#7D9097")
    ax.axhline(0, lw=.6, color="#7D9097")
    ax.set(xlabel="GSE190452 coefficient", ylabel="Hodge coefficient",
           xlim=(-1.36, .99), ylim=(-1.02, 1.12), xticks=[-1,-.5,0,.5], yticks=[-1,-.5,0,.5,1])
    ax.tick_params(labelsize=7.8, pad=2)
    ax.scatter([], [], color="#008D83", s=13, label=f"{repeated.sum()} concordant")
    ax.scatter([], [], color="#C5CDD2", s=13, label=f"{(~repeated).sum():,} other")
    ax.legend(loc="center", bbox_to_anchor=(.49, 1.10), ncol=2, frameon=False,
              fontsize=7.8, handlelength=.9, columnspacing=1.5, handletextpad=.3)
    save(fig, "A_clock_genes.pdf")



if __name__ == "__main__":
    plot_genes()
