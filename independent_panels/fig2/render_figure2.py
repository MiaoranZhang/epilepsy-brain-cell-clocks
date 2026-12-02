"""Reproduce Figure 2 A–G from the full-nuclei analysis tables and frozen network.

Run with Python 3.10+ and matplotlib, pandas, numpy, scipy and PyMuPDF.
All seven PDF pages are plotted from data by the archive's original Figure 2
routines. Each PNG renders its own individual PDF page at 300 dpi.
"""
import argparse
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import fitz
import pandas as pd


HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
WORK = Path(os.environ.get("PANEL_WORKDIR", REPO / "panel_work")).resolve()
CODE = HERE / "plotting"
DATA = WORK / "results" / "Figure2" / "full_nuclei"
DEFAULT_OUT = WORK / "figures" / "Figure2" / "panels"
PLOTTERS = ("clock_genes.py", "sample_heatmaps.py", "venn_panel.py", "matched_panel.py",
            "linking_shared.py", "expression_panel.py", "network_panel.py")

PANELS = {
    "A": ("A_clock_genes.pdf", "clock_genes.py:plot_genes", "clocks, 559 of 2760 concordant"),
    "B": ("B_sample_heatmap.pdf", "sample_heatmaps.py:compact", "559 clock genes x 8 GSE190452 samples; 332 up / 227 down"),
    "C": ("C_link.pdf", "venn_panel.py:overlap_panel", "203 differential TFs; 61 linked to clock hits; 11 in intersection"),
    "D": ("D_matched_enrichment.pdf", "matched_panel.py:primary_enrichment/draw", "11 displayed of 72 BH-corrected TF networks"),
    "E": ("E_expression.pdf", "expression_panel.py:draw", "4 TFs; positive nuclei plotted; whole-nucleus MAST; 13997 controls and 6618 cases"),
    "F": ("F_shared.pdf", "linking_shared.py:plot_shared", "121 different targets; 14 observed combinations; 22 four-way shared"),
    "G": ("G_network.pdf", "network_panel.py:draw_panel", "4 TFs; 6 displayed target genes; 11 predicted edges"),
}


def compare_stat_tables(work):
    """Independently verify every regenerated set, count, P/q and membership table."""
    copies = []
    for folder in ("tables", "source_data"):
        for f in sorted((work / folder).glob("*")):
            if f.suffix == ".tsv":
                copies.append((f, DATA / folder / f.name, "\t"))
            elif f.suffix == ".csv":
                copies.append((f, DATA / "sample_heatmaps" / f.name, ","))
    assert len(copies) == 12, [f.name for f, _, _ in copies]
    for calc, expected, sep in copies:
        left = pd.read_csv(calc, sep=sep)
        right = pd.read_csv(expected, sep=sep)
        pd.testing.assert_frame_equal(left, right, check_exact=False, atol=1e-13, rtol=1e-10,
                                      obj=calc.name)
    return len(copies)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--dpi", type=int, default=300)
    parser.add_argument("--check-reference-tables", action="store_true",
                        help="Compare the 12 regenerated tables against supplied reference outputs.")
    args = parser.parse_args()
    if args.dpi <= 0:
        parser.error("--dpi must be positive")
    with tempfile.TemporaryDirectory(prefix="fig2_direct_") as tmp:
        work = Path(tmp)
        env = os.environ.copy()
        env.update(FIGURE2_OUTPUT=str(work), PYTHONDONTWRITEBYTECODE="1", PYTHONUTF8="1",
                   MPLBACKEND="Agg")
        (work / "panels").mkdir()
        (work / "tables").mkdir()
        for plotter in PLOTTERS:
            subprocess.run([sys.executable, "-B", str(CODE / plotter)], env=env, check=True)
        if args.check_reference_tables:
            print(f"Verified {compare_stat_tables(work)} recomputed tables against supplied references.")
        export = work / "deliver"
        export.mkdir()
        rows = []
        for letter, (file, routine, result) in PANELS.items():
            name = f"Figure2{letter}"
            pdf = export / f"{name}.pdf"
            png = export / f"{name}.png"
            shutil.copyfile(work / "panels" / file, pdf)
            with fitz.open(pdf) as doc:
                assert len(doc) == 1
                page = doc[0]
                assert any(line.split()[:1] == [letter] for line in page.get_text().splitlines()), name
                page.get_pixmap(dpi=args.dpi, alpha=False).save(png)
            rows.append(dict(panel=name, plotting_routine=routine, verified_result=result,
                             png_dpi=args.dpi, pdf_sha256=hashlib.sha256(pdf.read_bytes()).hexdigest(),
                             png_sha256=hashlib.sha256(png.read_bytes()).hexdigest()))
        pd.DataFrame(rows).to_csv(export / "render_checks.tsv", sep="\t", index=False, encoding="utf-8-sig")
        args.out.mkdir(parents=True, exist_ok=True)
        for f in export.iterdir():
            shutil.copy2(f, args.out / f.name)
        print(f"Wrote {len(rows)} independent panels to {args.out}")


if __name__ == "__main__":
    main()
