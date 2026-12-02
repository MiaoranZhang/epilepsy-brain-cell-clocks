"""Draw the two 559-gene sample-expression atlases from the archived expression matrices.

Run with Python, NumPy, pandas, Matplotlib, PyMuPDF and Arial. The original PDFs
are not inputs. The clock coefficients and tests come from the full-nuclei model.
"""
import argparse
import os
from pathlib import Path
import shutil
import sys
import tempfile

import fitz
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
WORK = Path(os.environ.get("PANEL_WORKDIR", HERE.parents[1] / "panel_work")).resolve()
DEFAULT_OUT = WORK / "figures" / "FigureS1" / "panels" / "gene_atlases"


def verify_model(genes, model_dir, cohorts):
    fixed = pd.read_csv(model_dir / "inputs" / "Figure2_all_fixed_genes.tsv.gz", sep="\t")
    clock = fixed.loc[(fixed.cell_type == "Excitatory_Neurons") & (fixed.family == "clock")]
    assert len(clock) == 3922 and clock.gene.is_unique
    selected = clock.loc[
        (clock.q_family_GSE190452 < .05) & (clock.q_family_Hodge < .05)
        & (clock.coef_GSE190452 * clock.coef_Hodge > 0)
    ].set_index("gene")
    assert len(selected) == 559 and set(selected.index) == set(genes.index)
    for cohort in cohorts:
        for column in ("coef", "p", "q_family"):
            np.testing.assert_allclose(genes[cohort + "_" + column],
                                       selected.loc[genes.index, column + "_" + cohort],
                                       atol=1e-14, rtol=1e-10)


def verify_pdf(pdf, cohort, key, genes, formatter):
    """Check the actual exported strings on each page against the source rows."""
    sample_lines = []
    for row in key.itertuples(index=False):
        sample_lines.extend((row.sample_label, f"{row.n_nuclei:,}"))
    with fitz.open(pdf) as doc:
        assert len(doc) == 8
        for page_num, page in enumerate(doc):
            start = page_num * 70
            stop = min(start + 70, len(genes))
            lines = page.get_text().splitlines()
            assert lines[1] == f"{start + 1}–{stop} / 559"
            assert lines[9:25] == sample_lines, (cohort, page_num, "samples and nucleus counts")
            entries = []
            for gene, row in genes.iloc[start:stop].iterrows():
                entries.extend((gene, formatter(row[cohort + "_coef"], 3),
                                formatter(row[cohort + "_clock_contribution_years"], 4)))
            assert lines[25:-5] == entries, (cohort, page_num, "gene identities, coefficients and contributions")
            assert lines[-1] == f"{page_num + 1} / 8"


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", default=DEFAULT_OUT, type=Path)
    args = cli.parse_args()
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(HERE / "plotting"))
    with tempfile.TemporaryDirectory(prefix="s1_gene_atlases_") as tmp:
        os.environ["FIGURE2_OUTPUT"] = tmp
        import sample_heatmaps as heatmaps

        genes, samples, _, matrices = heatmaps.load_tables()
        verify_model(genes, heatmaps.DATA.parent, heatmaps.COHORTS)
        verified = []
        for cohort in heatmaps.COHORTS:
            key = samples.loc[samples.cohort == cohort].sort_values("plot_column")
            heatmaps.named(cohort, key, genes, matrices[cohort])
            pdf = heatmaps.HERE / f"{cohort}_gene_atlas.pdf"
            verify_pdf(pdf, cohort, key, genes, heatmaps.signed)
            verified.append((pdf, f"{cohort}_559_clock_genes_by_sample.pdf"))
            print(f"{cohort}: 8 pages, 559 genes, 8 samples, {key.n_nuclei.sum()} nuclei verified")
        args.out.mkdir(parents=True, exist_ok=True)
        for pdf, filename in verified:
            shutil.copyfile(pdf, args.out / filename)


if __name__ == "__main__":
    main()
