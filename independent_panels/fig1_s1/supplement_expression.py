"""Render the Hodge sample heatmap and age association from their archived tables."""
from pathlib import Path

import fitz
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd


COHORTS = ("GSE190452", "Hodge")
GROUPS = ("Control", "Epilepsy")
NAMES = {"GSE190452": "B_sample_heatmap", "Hodge": "S1C_Hodge"}
INK, MUTED, TEAL, PALE = "#192D3C", "#526672", "#007D80", "#D3DEE2"
GROUP_COLOR = {"Control": "#607D99", "Epilepsy": "#C76D4E"}
NORM = Normalize(-2.5, 2.5)
CMAP = LinearSegmentedColormap.from_list("sample_expression", [
    (0, "#295D8C"), (.30, "#79A7BE"), (.50, "#FAF9F5"),
    (.70, "#E5AC8B"), (1, "#AE4C36")], N=511)
plt.rcParams.update({"font.family": "Arial", "font.weight": "bold", "font.size": 8,
                     "pdf.fonttype": 42, "text.color": INK, "savefig.facecolor": "white"})


def load_tables(data):
    genes = pd.read_csv(data / "gene_statistics.csv", index_col="gene")
    samples = pd.read_csv(data / "sample_manifest.csv")
    totals = pd.read_csv(data / "clock_totals.csv", index_col="cohort")
    assert genes.index.is_unique and np.array_equal(genes.plot_row, np.arange(1, 560))
    assert genes.GSE190452_coef.is_monotonic_decreasing and genes.MAST_direction.eq("up").sum() == 332
    assert (genes.GSE190452_coef * genes.Hodge_coef > 0).all()
    matrices = {}
    for co in COHORTS:
        key = samples.loc[samples.cohort.eq(co)].sort_values("plot_column")
        assert key.sample_id.is_unique and key.sample_label.is_unique
        assert key.group.tolist() == ["Control"] * 4 + ["Epilepsy"] * 4
        means = pd.read_csv(data / f"{co}_sample_mean_log1p_CP10K.csv", index_col="gene")
        z = pd.read_csv(data / f"{co}_sample_z.csv", index_col="gene")
        assert list(z.columns) == list(means.columns) == list(key.sample_id)
        assert z.index.equals(genes.index) and means.index.equals(genes.index)
        expected = means.sub(means.mean(axis=1), axis=0).div(means.std(axis=1, ddof=1).replace(0, np.nan), axis=0)
        np.testing.assert_allclose(z, expected.fillna(0), atol=1e-10)
        assert z.to_numpy().min() >= -2.5 and z.to_numpy().max() <= 2.5
        assert genes[f"{co}_q_family"].lt(.05).all()
        np.testing.assert_allclose(genes[f"{co}_clock_contribution_years"].sum(), totals.at[co, "concordant_559"])
        matrices[co] = z
    return genes, samples, totals, matrices


def canvas(w, h):
    fig = plt.figure(figsize=(w/72, h/72), facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, w), ylim=(h, 0))
    ax.set_axis_off()
    return fig, ax


def label(ax, x, y, value, size=8, align="left", **opts):
    options = {"ha": align, "va": "center", "fontsize": size, "clip_on": False}
    options.update(opts)
    return ax.text(x, y, value, **options)


def rect(ax, x, y, w, h, color):
    return ax.add_patch(Rectangle((x, y), w, h, facecolor=color, edgecolor="none"))


def image(ax, values, x, width, top, bottom):
    ax.imshow(values, extent=(x, x+width, bottom, top), origin="upper", aspect="auto",
              interpolation="none", cmap=CMAP, norm=NORM, zorder=0)


def scale(ax, x, y, width):
    image(ax, np.linspace(-2.5, 2.5, 511)[None, :], x, width, y, y+4)
    for at, word in [(x, "−2.5"), (x+width/2, "0"), (x+width, "+2.5")]:
        label(ax, at, y+9.4, word, 7.1, "center", color=MUTED)


def header(ax, co, row):
    if co == "GSE190452":
        label(ax, 3, 9, "B", 12)
        label(ax, 19, 9, co, 10.5)
    else:
        label(ax, 3, 9, "C", 12)
        label(ax, 19, 9, co, 10.5)
    for x, color, name in [(114, TEAL, "DE (559)"), (184, PALE, "Other (3,363)")]:
        rect(ax, x, 6, 6, 6, color)
        label(ax, x+10, 9, name, 7.8)
    x, unit = 29, 13.05
    rect(ax, x, 20, row.concordant_559*unit, 12, TEAL)
    rect(ax, x+row.concordant_559*unit, 20, row.other_3363*unit, 12, PALE)
    label(ax, x+row.concordant_559*unit/2, 26.2, f"{row.concordant_559:+.2f}", 7.8, "center", color="white")
    label(ax, x+row.net_years*unit+4, 26.2, f"{row.net_years:+.2f} yr", 8.1)


def columns(key, width, lefts):
    for group, x0 in zip(GROUPS, lefts):
        arm = key.loc[key.group.eq(group)]
        step = width / len(arm)
        for j, row in enumerate(arm.itertuples(index=False)):
            yield row, x0 + j*step, step


def compact(co, key, genes, totals, z, output):
    fig, ax = canvas(281, 177)
    header(ax, co, totals.loc[co])
    top, bottom, gap = 51, 129.3, .85
    up = int(genes.MAST_direction.eq("up").sum())
    end_up = top + (bottom-top-gap)*up/len(genes)
    start_down = end_up + gap
    label(ax, 13, 41.8, "MAST", 7, "center", color=MUTED)
    for y, arrow, n in [((top+end_up)/2, "↑", up), ((start_down+bottom)/2, "↓", len(genes)-up)]:
        label(ax, 13, y-4, arrow, 9.6, "center", color=MUTED)
        label(ax, 13, y+4.3, str(n), 7.5, "center", color=MUTED)
    lefts, width = [29, 154], 120
    for group, left in zip(GROUPS, lefts):
        label(ax, left+width/2, 41, group, 8.6, "center")
        rect(ax, left, 47.1, width, 2, GROUP_COLOR[group])
    sample_labels = []
    for row, left, step in columns(key, width, lefts):
        v = z[[row.sample_id]].to_numpy()
        image(ax, v[:up], left+.25, step-.5, top, end_up)
        image(ax, v[up:], left+.25, step-.5, start_down, bottom)
        sample_labels.append(label(ax, left+step*.66, bottom+2.2, row.sample_label, 7.6, "right",
                                   va="top", rotation=31, rotation_mode="anchor"))
    label(ax, 86, 169.4, "Across-sample z", 7.5, "right", color=MUTED)
    scale(ax, 98, 163, 90)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for artist in ax.texts:
        b = artist.get_window_extent(renderer)
        assert b.x0 >= -.2 and b.x1 <= fig.bbox.width+.2 and b.y0 >= -.2 and b.y1 <= fig.bbox.height+.2, artist.get_text()
    for artist in sample_labels:
        screen = artist.get_window_extent(renderer)
        assert ax.transData.inverted().transform((screen.x0, screen.y0))[1] <= 160, artist.get_text()
    p = output / "FigureS1C.pdf"
    fig.savefig(p, metadata={"Title": NAMES[co]})
    plt.close(fig)


def age_panel(archive, output):
    estimates = pd.read_csv(archive / "results/FigureS1/reference_age.csv").set_index("gene")
    estimates = estimates.loc[["FOSB", "FOS"], "adult_contrast"] * 1e3
    ink, muted, teal = "#192D3C", "#526672", "#007D80"
    with plt.rc_context({"font.family":"Arial", "font.weight":"bold", "pdf.fonttype":42,
                         "text.color":ink, "axes.labelcolor":ink, "xtick.color":muted,
                         "ytick.color":ink, "axes.edgecolor":muted}):
        fig = plt.figure(figsize=(273/72,191.4875/72), facecolor="white")
        fig.text(.012,.98,"D",va="top",fontsize=12)
        fig.text(.072,.98,"Age association in reference neurons",va="top",fontsize=9.4)
        fig.text(.072,.825,"GSE291605  ·  Excitatory neurons",fontsize=8.3)
        fig.text(.072,.753,"Predicted expression at age 55 minus age 45",fontsize=8,color=muted,weight="normal")
        ax = fig.add_axes([.19,.26,.72,.40])
        for y,(gene,v) in zip([1,0],estimates.items()):
            ax.hlines(y,0,v,color="#B8D4D2",lw=1.6)
            ax.scatter(v,y,s=32,c=teal,zorder=3)
            ax.text(v+.13,y,f"{v:.2f}",va="center",fontsize=8.4)
        ax.set(yticks=[1,0],yticklabels=estimates.index,xticks=[0,1,2,3,4],xlim=(0,4.65),ylim=(-.55,1.55))
        ax.set_xlabel("Predicted expression difference (× $10^{-3}$)",fontsize=8.2,labelpad=6,weight="bold")
        for tick in ax.get_yticklabels():tick.set(fontstyle="italic",fontweight="normal",fontsize=9.2)
        ax.tick_params(axis="x",labelsize=7.7,length=2.6,pad=3)
        ax.tick_params(axis="y",length=0,pad=5)
        for side in ["left","top","right"]:ax.spines[side].set_visible(False)
        ax.spines["bottom"].set_linewidth(.7)
        fig.savefig(output / "FigureS1D.pdf",facecolor="white")
        plt.close(fig)



def render(archive, output):
    data = archive / "results/Figure2/full_nuclei/sample_heatmaps"
    genes, samples, totals, matrices = load_tables(data)
    key = samples.loc[samples.cohort.eq("Hodge")].sort_values("plot_column")
    compact("Hodge", key, genes, totals, matrices["Hodge"], output)
    age_panel(archive, output)
