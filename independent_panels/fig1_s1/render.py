"""Recreate Figure 1 A–J and Figure S1 A–D independently, on one fresh page per panel.

Point PANEL_WORKDIR or --archive at the prepared input directory. Use --skip-artwork
to reproduce all data panels when the author's original vector illustration is unavailable.
"""
import argparse
import hashlib
import importlib.util
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import sys

for thread_pool in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[thread_pool] = "1"
sys.dont_write_bytecode = True

import fitz
import numpy as np
import pandas as pd
from scipy.stats import pearsonr
from statsmodels.stats.multitest import multipletests

from supplement_expression import render as render_supplement


HERE = Path(__file__).resolve().parent
REPOSITORY = HERE.parents[1]
MODELS = ["sc", "pseudobulk_celltype", "pseudobulk_celltype_bootstrapped", "GMA"]
KEY = ["cohort", "model", "cell_type"]


def reconstruct_correlations(scores, reference, out):
    """Independent Pearson tests from donor predictions, followed by within-model six-class BH."""
    read = lambda filename: pd.read_csv(scores / filename, sep="\t")
    native = read("baseline_control_donors.tsv").assign(model="sc")
    gma = read("scAgeClock_donor_predictions.tsv").assign(model="GMA")
    pooled = pd.concat([read(f"mural_{co}.tsv") for co in ("Hodge", "GSE190452")])
    pooled = pooled[~pooled.model.eq("sc")].rename(columns={"prediction": "predicted_age"})
    donor_scores = pd.concat([native, pooled, gma], ignore_index=True)
    assert not donor_scores.duplicated(KEY + ["donor"]).any()
    tests = []
    for (cohort, model, cell_type), frame in donor_scores.groupby(KEY):
        r, p = pearsonr(frame.age, frame.predicted_age)
        tests.append(dict(cohort=cohort, model=model, cell_type=cell_type, r=r, p=p,
                          n_donors=len(frame), n_nuclei=frame.n_nuclei.sum()))
    values = pd.DataFrame(tests)
    values["q"] = values.groupby(["cohort", "model"]).p.transform(lambda p: multipletests(p, method="fdr_bh")[1])
    assert len(values) == 48 and (values.groupby(["cohort", "model"]).size() == 6).all()
    archived = pd.read_csv(reference, sep="\t")
    archived = archived[archived.model.isin(MODELS)]
    columns = ["n_donors", "n_nuclei", "r", "p", "q"]
    left = values.set_index(KEY).sort_index()[columns]
    right = archived.set_index(KEY).sort_index()[columns]
    assert left.index.equals(right.index)
    np.testing.assert_allclose(left, right, rtol=1e-8, atol=2e-12)
    values.to_csv(out, sep="\t", index=False)
    print(f"Figure 1F: {len(values)} tests, {values.q.lt(.05).sum()} within-model BH q<0.05")
    return f"48 donor Pearson/P/BH tests; {values.q.lt(.05).sum()} q<0.05; all cells matched archived table"


def reconstruct_shifts(archive, tables, transfer, stage):
    """Use the archived fitting function itself on all eligible nuclei, then recompute BH and ECDF inputs."""
    source = REPOSITORY / "figure1" / "clocks" / "mixed_models.py"
    # The analysis module reads CLOCK_DATA_ROOT at import time; fit_group uses only its supplied frame.
    os.environ.setdefault("CLOCK_DATA_ROOT", str(archive))
    spec = importlib.util.spec_from_file_location("archived_clock_mixed_model", source)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    nuclei = pd.read_csv(transfer / "all_clock_cells.csv.gz")
    saved = pd.read_csv(tables / "primary_mixedlm_results.csv").set_index(["cohort", "label"]).sort_index()
    assert not nuclei.duplicated(["cohort", "cell_id"]).any()
    fits = []
    for (cohort, cell_type), group in nuclei.groupby(["cohort", "cell_type"]):
        fit = module.fit_group(group, "age + C(sex) + case", reml=True)
        assert fit["status"] == saved.at[(cohort, cell_type), "status"], (cohort, cell_type, fit)
        residuals = group.clock_age - fit["calibration_intercept"] - fit["calibration_age_slope"] * group.age
        np.testing.assert_allclose(residuals, group.age_residual, atol=1e-8, rtol=0)
        nuclei.loc[group.index, "age_residual"] = residuals
        fits.append(dict(cohort=cohort, label=cell_type, **fit))
    estimates = pd.DataFrame(fits)
    estimates["q_BH"] = estimates.groupby("cohort").p.transform(lambda p: multipletests(p.fillna(1), method="fdr_bh")[1])
    estimates.loc[estimates.p.isna(), "q_BH"] = np.nan
    columns = ["effect", "ci_low", "ci_high", "p", "q_BH"]
    fresh = estimates.set_index(["cohort", "label"]).sort_index()[columns]
    assert saved.index.equals(fresh.index) and fresh.effect.notna().sum() == 11
    np.testing.assert_allclose(fresh, saved[columns], rtol=1e-4, atol=3e-5, equal_nan=True)
    print("Figure 1G–J: 11 estimable fits and Hodge microglia NE;",
          f"largest absolute difference in effect {abs(fresh.effect-saved.effect).max():.3g} years")
    estimates.to_csv(stage / "primary_mixedlm_results.csv", index=False)
    nuclei.to_csv(stage / "all_clock_cells.csv.gz", index=False)
    return f"11 estimable of 12; Hodge microglia NE; max absolute effect difference {abs(fresh.effect-saved.effect).max():.3g} years"


def author_workflow(source, output):
    """Preserve the author's original illustration as vectors and add its independent panel label."""
    with fitz.open(source) as original, fitz.open() as target:
        assert len(original) == 1 and "Single-nucleus clock scoring" in original[0].get_text()
        rows = original[0].get_text().splitlines()
        assert rows.count("A") == 0 and rows.count("4 cohorts") == 1 and rows.count("206 donors") == 1
        width = 210 / 25.4 * 72
        size = original[0].rect
        bottom = 7 + (width - 36) * size.height / size.width
        page = target.new_page(width=width, height=bottom+6)
        page.show_pdf_page(fitz.Rect(26, 7, width-10, bottom), original, 0)
        # The sole new element is the figure letter. All diagram paths/text remain original.
        page.insert_text((11.35, 20.4), "A", fontname="hebo", fontsize=13, color=(.094,.169,.224))
        target.set_metadata({"title": "Figure 1A | Author-drawn study design"})
        target.save(output, deflate=True, garbage=4)


def rasterize(outputs, dpi):
    for file in outputs:
        with fitz.open(file) as pdf:
            assert len(pdf) == 1
            page = pdf[0]
            text = page.get_text().strip()
            assert text and file.stem[-1] in text.split(), (file, text[:100])
            page.get_pixmap(dpi=dpi, alpha=False).save(file.with_suffix(".png"))


def audit_published_panels(archive, folders, f_stats, shift_stats, *, include_artwork):
    """Read back the independent PDFs and compare key labels against the current main figures."""
    checks = {
        "Figure1A": "author vector; 4 cohorts and 206 donors occur once",
        "Figure1B": "65,207 distinct nuclei; recomputed case coverage",
        "Figure1C": "14 markers x 8 classes; verified detection counts and gene-wise scaling",
        "Figure1D": "15,928 distinct nuclei; recomputed case coverage",
        "Figure1E": "14 markers x 8 classes; verified detection counts and gene-wise scaling",
        "Figure1F": f_stats, "Figure1G": shift_stats, "Figure1H": shift_stats,
        "Figure1I": "full empirical CDF of recomputed per-nucleus age residuals",
        "Figure1J": "full empirical CDF of recomputed per-nucleus age residuals",
        "FigureS1A": "4 donors, 41,350 controls' nuclei; r, MAE and n verified in six classes",
        "FigureS1B": "4 donors, 14,981 controls' nuclei; r, MAE and n verified in six classes",
        "FigureS1C": "559 genes x 8 Hodge donors; gene-wise z recomputed from unscaled sample means",
        "FigureS1D": "GSE291605; age 55 minus age 45: FOSB 0.00380159, FOS 0.00174152",
    }
    if not include_artwork:
        del checks["Figure1A"]
    rows = []
    for folder in folders:
        composite = archive / "figures" / folder.name / (folder.name + ".pdf")
        original_text = None
        if composite.is_file():
            with fitz.open(composite) as published:
                original_text = published[0].get_text()
        for paper in sorted(folder.glob("*.pdf")):
            with fitz.open(paper) as drawn:
                result = drawn[0].get_text()
            if paper.stem == "Figure1A":
                for phrase in ("4 cohorts", "206 donors"):
                    assert result.count(phrase) == 1
                    if original_text is not None:
                        assert original_text.count(phrase) == 1
            elif paper.stem == "FigureS1D":
                for phrase in ("3.80", "1.74", "GSE291605"):
                    assert phrase in result
                    if original_text is not None:
                        assert phrase in original_text
            rows.append(dict(panel=paper.stem, source_check=checks[paper.stem],
                             pdf_sha256=hashlib.sha256(paper.read_bytes()).hexdigest(),
                             png_sha256=hashlib.sha256(paper.with_suffix(".png").read_bytes()).hexdigest()))
    assert len(rows) == len(checks)
    return pd.DataFrame(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=Path(os.environ.get("PANEL_WORKDIR", REPOSITORY / "panel_work")))
    parser.add_argument("--transfer", type=Path, help="Nucleus coordinates, controls and per-nucleus clock scores")
    parser.add_argument("--hodge", type=Path, help="Directory containing Hodge_UMAP.csv.gz")
    parser.add_argument("--clock-scores", type=Path, help="Directory of four-model donor prediction tables")
    parser.add_argument("--rscript", default=os.environ.get("RSCRIPT") or shutil.which("Rscript"))
    parser.add_argument("--artwork", type=Path, help="Original single-page workflow PDF for Figure 1A")
    parser.add_argument("--skip-artwork", action="store_true", help="Render Figure 1B-J and S1A-D only")
    parser.add_argument("--dpi", type=int, default=300)
    options = parser.parse_args()
    archive = options.archive.resolve()
    if options.rscript is None:
        parser.error("Set RSCRIPT or pass --rscript with the path to Rscript.")
    if options.dpi <= 0:
        parser.error("--dpi must be a positive integer.")
    artwork = options.artwork or archive / "inputs/artwork/clock_workflow_v2.pdf"
    if not options.skip_artwork and not artwork.is_file():
        parser.error(f"Supply the author-drawn Figure 1A PDF at {artwork}, pass --artwork, or use --skip-artwork.")
    tables = archive / "results/Figure1"
    transfer = options.transfer or archive / "inputs/transfer"
    hodge = options.hodge or archive / "inputs/hodge"
    scores = options.clock_scores or archive / "inputs/clock_scores"

    def draw(script, *args):
        env = os.environ.copy()
        if os.name == "nt":
            env["LC_ALL"] = env["LANG"] = "en_US.UTF-8"
        subprocess.run([options.rscript, "--vanilla", str(HERE / script), *map(str,args)], env=env, check=True)

    with tempfile.TemporaryDirectory(prefix="direct-clock-panels-") as temp:
        stage = Path(temp)
        f1, s1 = stage / "Figure1", stage / "FigureS1"
        f1.mkdir()
        s1.mkdir()
        if not options.skip_artwork:
            author_workflow(artwork, f1 / "Figure1A.pdf")
        draw("atlas_markers.R", transfer, hodge, tables, f1)
        reconstructed = stage / "donor_clock_correlations.tsv"
        correlation_report = reconstruct_correlations(scores, tables / "control_benchmark/Figure1F_donor_correlations.tsv", reconstructed)
        draw("clock_correlations.R", reconstructed, f1 / "Figure1F.pdf")
        shift_report = reconstruct_shifts(archive, tables, transfer, stage)
        draw("clock_shifts.R", stage, stage, f1)
        draw("supplement_controls.R", transfer, tables, s1)
        render_supplement(archive, s1)
        for folder, letters in ((f1, "BCDEFGHIJ" if options.skip_artwork else "ABCDEFGHIJ"), (s1, "ABCD")):
            files = [folder / (folder.name + letter + ".pdf") for letter in letters]
            rasterize(files, options.dpi)
        audit = audit_published_panels(archive, (f1,s1), correlation_report, shift_report,
                                      include_artwork=not options.skip_artwork)
        for folder in (f1,s1):
            dest = archive / "figures" / folder.name / "panels"
            dest.mkdir(parents=True, exist_ok=True)
            for file in sorted(folder.iterdir()):
                shutil.copyfile(file, dest / file.name)
            print(folder.name, len(list(folder.glob("*.pdf"))), "independent panels")
        report_dir = archive / "checks"
        report_dir.mkdir(exist_ok=True, parents=True)
        audit.to_csv(report_dir / "figure1_s1_panels.tsv", sep="\t", index=False, encoding="utf-8-sig")


if __name__ == "__main__":
    main()
