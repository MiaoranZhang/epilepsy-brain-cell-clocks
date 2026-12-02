"""Draw Figure 2B and the Hodge supplement from sample-level expression tables."""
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


from locations import OUTPUT, DATA as FIGDATA
HERE = OUTPUT / "panels"
HERE.mkdir(exist_ok=True)
DATA = FIGDATA / "full_nuclei" / "sample_heatmaps"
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


def load_tables():
    genes = pd.read_csv(DATA / "gene_statistics.csv", index_col="gene")
    samples = pd.read_csv(DATA / "sample_manifest.csv")
    totals = pd.read_csv(DATA / "clock_totals.csv", index_col="cohort")
    assert genes.index.is_unique and np.array_equal(genes.plot_row, np.arange(1, 560))
    assert genes.GSE190452_coef.is_monotonic_decreasing and genes.MAST_direction.eq("up").sum() == 332
    assert (genes.GSE190452_coef * genes.Hodge_coef > 0).all()
    matrices = {}
    for co in COHORTS:
        key = samples.loc[samples.cohort.eq(co)].sort_values("plot_column")
        assert key.sample_id.is_unique and key.sample_label.is_unique
        assert key.group.tolist() == ["Control"] * 4 + ["Epilepsy"] * 4
        means = pd.read_csv(DATA / f"{co}_sample_mean_log1p_CP10K.csv", index_col="gene")
        z = pd.read_csv(DATA / f"{co}_sample_z.csv", index_col="gene")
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


def compact(co, key, genes, totals, z):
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
    p = HERE / (NAMES[co]+".pdf")
    fig.savefig(p, metadata={"Title": NAMES[co]})
    plt.close(fig)
    with fitz.open(p) as doc:
        assert doc[0].rect == fitz.Rect(0, 0, 281, 177)
        doc[0].get_pixmap(dpi=600, alpha=False).save(p.with_suffix(".png"))


def signed(value, precision):
    txt = f"{value:+.{precision}f}"
    return f"{value:+.1e}" if value != 0 and float(txt) == 0 else txt


def named(co, key, genes, z):
    per_page = 70
    p = HERE / f"{co}_gene_atlas.pdf"
    with PdfPages(p, metadata={"Title": f"{co} | Sample expression in excitatory neurons"}) as pdf:
        for first in range(0, len(genes), per_page):
            last = min(first+per_page, len(genes))
            sub = genes.iloc[first:last]
            fig, ax = canvas(595.28, 841.89)
            label(ax, 18, 23, f"{co}  |  Excitatory neurons", 14)
            label(ax, 573, 23, f"{first+1}–{last} / {len(genes)}", 9, "right", color=MUTED)
            lefts, width = [110, 274], 159
            for group, left in zip(GROUPS, lefts):
                label(ax, left+width/2, 44, group, 9, "center")
                rect(ax, left, 50, width, 2, GROUP_COLOR[group])
            label(ax, 103, 61.5, "Sample", 7.7, "right", color=MUTED)
            label(ax, 103, 73, "Nuclei", 7.7, "right", color=MUTED)
            label(ax, 18, 79, "Gene", 8.6)
            label(ax, 503, 76, "MAST coef.", 8.2, "right")
            label(ax, 575, 76, "Clock (yr)", 8.2, "right")
            y0, dy = 87, 10.0
            for row, left, step in columns(key, width, lefts):
                center = left+step/2
                label(ax, center, 61.5, row.sample_label, 7.0, "center")
                label(ax, center, 73, f"{row.n_nuclei:,}", 7.3, "center", color=MUTED)
                image(ax, z.loc[sub.index, [row.sample_id]].to_numpy(), left+.32, step-.64,
                      y0, y0+dy*len(sub))
            for i, (gene, v) in enumerate(sub.iterrows()):
                y = y0 + dy*(i+.5)
                label(ax, 18, y, gene, 8.1, style="italic", weight="normal")
                label(ax, 503, y, signed(v[co+"_coef"], 3), 7.8, "right", weight="normal")
                label(ax, 575, y, signed(v[co+"_clock_contribution_years"], 4),
                      7.8, "right", weight="normal")
            label(ax, 103, 811, "Across-sample z", 8, "right", color=MUTED)
            scale(ax, 116, 803, 87)
            label(ax, 575, 811, f"{first//per_page+1} / {int(np.ceil(len(genes)/per_page))}",
                  8, "right", color=MUTED)
            pdf.savefig(fig)
            plt.close(fig)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gene-atlases", action="store_true", help="Write both gene-labelled multipage PDFs.")
    args = parser.parse_args()
    genes, samples, totals, matrices = load_tables()
    for co in COHORTS:
        key = samples.loc[samples.cohort.eq(co)].sort_values("plot_column")
        compact(co, key, genes, totals, matrices[co])
        if args.gene_atlases:
            named(co, key, genes, matrices[co])
        print(co, matrices[co].shape, key.sample_label.to_list(), flush=True)
