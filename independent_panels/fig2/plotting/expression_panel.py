"""Render Figure 2E from the full-nucleus GSE190452 results."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import colors
from scipy.stats import gaussian_kde


from locations import DATA as ARCHIVE, OUTPUT as HERE, RESULTS
JUN = RESULTS / "JUN"
GENES = ["FOS", "FOSB", "JUND", "JUNB"]
GROUP_PALETTE = ["#497DAB", "#E06E45"]
INK = "#1C2B39"
plt.rcParams.update({
    "font.family": "Arial", "font.weight": "bold", "axes.labelweight": "bold",
    "axes.edgecolor": INK, "xtick.color": INK, "ytick.color": INK, "text.color": INK,
    "font.size": 7.5, "axes.linewidth": 0.8, "pdf.fonttype": 42, "svg.fonttype": "none",
})


def inputs():
    positives = pd.concat([pd.read_csv(path, sep="\t") for path in
                           (ARCHIVE / "Figure2E_positive_points.tsv", JUN / "positive_points.tsv")])
    summaries = pd.concat([pd.read_csv(path, sep="\t") for path in
                           (ARCHIVE / "Figure2E_detection_summary.tsv", JUN / "summary.tsv")])
    summaries = summaries.set_index(["gene", "case"])
    model = pd.read_csv(RESULTS / "MAST_GSE190452_Excitatory_Neurons.tsv", sep="\t")
    model = model.loc[model.family.eq("TF") & model.gene.isin(GENES)].set_index("gene")
    assert model.index.is_unique and set(model.index) == set(GENES)
    assert model.n_cells.eq(20615).all() and model.n_donors.eq(8).all()
    assert summaries.index.is_unique and len(summaries) == 8
    for gene in GENES:
        for case, total in enumerate([13997, 6618]):
            row = summaries.loc[(gene, case)]
            pts = positives.loc[positives.gene.eq(gene) & positives.case.eq(case), "positive_log1p_CP10K"]
            assert (pts.gt(0) & np.isfinite(pts)).all() and len(pts) == row.detected
            assert total == row.nuclei and row.donors == 4
            assert np.isclose(row.percent, 100 * len(pts) / total)
            assert np.isclose(pts.median(), row.positive_median, atol=2e-6)
            assert abs(np.log10(row.MAST_H_all_nuclei_P) - np.log10(model.loc[gene, "p"])) < 1e-5
    return positives, summaries, model


def positive_violin(ax, values, group, width, bandwidth, rng):
    # Shared within-gene bandwidth and bounded kernels. Every detected nucleus is drawn.
    density = gaussian_kde(values, bw_method=bandwidth / np.std(values, ddof=1))
    yy = np.linspace(values.min(), values.max(), 300)
    dd = density(yy)
    envelope = width * dd / dd.max()
    color = GROUP_PALETTE[group]
    ax.fill_betweenx(yy, group - envelope, group + envelope, fc=colors.to_rgba(color, 0.13),
                     ec=color, lw=1.15, zorder=2)
    jitter = rng.uniform(-1, 1, len(values)) * np.interp(values, yy, envelope) * 0.9
    ax.scatter(group + jitter, values, s=1.2, color=color, alpha=0.24, linewidths=0,
               rasterized=True, zorder=3)
    med = np.median(values)
    ax.plot([group - width * 0.40, group + width * 0.40], [med, med],
            color=INK, lw=1, solid_capstyle="round", zorder=4)


def draw():
    positives, summary, model = inputs()
    summary_out = summary.reset_index()[["gene", "case", "donors", "nuclei", "detected",
                                         "percent", "positive_median"]].copy()
    summary_out["group"] = summary_out.case.map({0:"Control", 1:"Epilepsy"})
    summary_out["all_nuclei_MAST_joint_P"] = summary_out.gene.map(model.p)
    summary_out["all_nuclei_MAST_TF_family_q"] = summary_out.gene.map(model.q_family)
    output_tables = HERE / "tables"
    output_tables.mkdir(exist_ok=True)
    summary_out.to_csv(output_tables / "E_detection_and_MAST.tsv", sep="\t", index=False)
    fig = plt.figure(figsize=(560 / 72, 181 / 72))
    fig.text(0.003, 0.947, "E", fontsize=12, va="center")
    fig.text(0.033, 0.947, "Expression in GSE190452 excitatory nuclei", fontsize=9.6, va="center")
    for x, group, color in zip([0.757, 0.87], ["Control", "Epilepsy"], GROUP_PALETTE):
        fig.add_artist(plt.Line2D([x], [0.947], marker="o", ms=6, mec="none",
                                  color=color, transform=fig.transFigure))
        fig.text(x + 0.013, 0.947, group, fontsize=7.5, va="center")
    rng = np.random.default_rng(20_261_124)  # Preserve the published point jitter.
    for j, gene in enumerate(GENES):
        left = 0.0025 + 0.25 * j
        fig.text(left + 0.123, 0.798, gene, ha="center", fontsize=10.5, fontstyle="italic")
        p = model.loc[gene, "p"]
        a, b = f"{p:.2e}".split("e")
        fig.text(left + 0.123, 0.707, rf"$P = {a}\times10^{{{int(b)}}}$",
                 ha="center", fontsize=7)
        ax = fig.add_axes([left + 0.030, 0.217, 0.086, 0.442])
        bx = fig.add_axes([left + 0.157, 0.217, 0.077, 0.442])
        for axy, ymax, ticks in [(ax, 4.2, [0, 2, 4]), (bx, 52, [0, 25, 50])]:
            axy.set(xlim=(-0.53, 1.53), ylim=(0, ymax), xticks=[], yticks=ticks)
            axy.tick_params(axis="y", labelsize=6.5, width=0.7, length=2, pad=1.8)
            axy.spines[["right", "top"]].set_visible(False)
        pts = positives.loc[positives.gene.eq(gene)]
        pooled = pts["positive_log1p_CP10K"].to_numpy()
        bandwidth = 0.9 * min(np.std(pooled, ddof=1), np.subtract(*np.percentile(pooled, [75, 25]))/1.34) * len(pooled)**(-0.2)
        for group, color in enumerate(GROUP_PALETTE):
            values = pts.loc[pts.case.eq(group), "positive_log1p_CP10K"].to_numpy()
            positive_violin(ax, values, group, 0.41, bandwidth, rng)
            rate = summary.loc[(gene, group), "percent"]
            bx.bar(group, rate, width=0.77, color=color, linewidth=0)
            bx.text(group, rate + 1.6, f"{rate:.1f}", ha="center", va="bottom", fontsize=6.7)
        fig.text(left + 0.073, 0.126, "Positive", fontsize=7.2, ha="center")
        fig.text(left + 0.194, 0.126, "Detected (%)", fontsize=7.2, ha="center")
        if j < len(GENES) - 1:
            fig.add_artist(plt.Line2D([left + 0.247] * 2, [0.12, 0.835], lw=0.5,
                                      color="#D7DFE6", transform=fig.transFigure))
    fig.text(0.003, 0.023, "Positive nuclei in log1p(CP10K)     •     MAST joint P across all nuclei"
             "     •     13,997 control and 6,618 epilepsy nuclei", fontsize=7.3)
    out = HERE / "panels" / "E_expression.pdf"
    out.parent.mkdir(exist_ok=True)
    fig.savefig(out, dpi=420)
    plt.close(fig)


if __name__ == "__main__":
    draw()
