"""Render individual historical and submission Figure 4/5 panels from tables."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
GROUPS = ("Figure4", "Figure5", "Figure4_submission")


def check_mouse_contrasts(arrays, effects):
    """Recompute the four time-specific contrasts in a shared replicate-block model."""
    kd = (arrays.treatment == "c-Fos").to_numpy(dtype=float)
    time = np.column_stack([(arrays.hours == t).to_numpy() for t in (1, 3, 6)])
    design = np.column_stack([np.ones(len(arrays)), kd, time, kd[:, None]*time,
                              (arrays.bio_rep == 2).to_numpy()])
    y = arrays.Doc2a_log2.to_numpy()
    beta = np.linalg.lstsq(design, y, rcond=None)[0]
    df = len(y) - np.linalg.matrix_rank(design)
    residual = y - design @ beta
    cov = np.linalg.inv(design.T @ design) * (residual @ residual) / df
    contrast = np.zeros((4, design.shape[1]))
    contrast[:, 1] = 1
    contrast[1:, 5:8] = np.eye(3)
    estimate = contrast @ beta
    se = np.sqrt(np.diag(contrast @ cov @ contrast.T))
    p = 2*stats.t.sf(np.abs(estimate / se), df)
    error = stats.t.ppf(.975, df)*se
    expected = effects[effects.hours.astype(str).isin(["0", "1", "3", "6"])].copy()
    expected = expected.sort_values("hours")
    observed = np.column_stack([estimate, estimate-error, estimate+error, p,
                                stats.false_discovery_control(p, method="bh")])
    np.testing.assert_allclose(observed, expected[["log2FC","lower","upper","p","q_four_times"]], atol=1e-7)


def prepare_tables(archive, destination):
    book = archive/"results"/"Figure4"/"TableS2_Figure4.xlsx"
    sheets = pd.read_excel(book, sheet_name=["Human_programs","Mouse_arrays","Mouse_contrasts",
                                              "Paired_loci","Locus_tracks"])
    programs = sheets["Human_programs"].query("mode == 'all' and program in ['FOS_full','FOSB_full']")
    effects = sheets["Mouse_contrasts"].query("gene == 'Doc2a' and mode == 'biorep_number_sensitivity'")
    assert len(programs) == 4 and len(sheets["Mouse_arrays"]) == 16
    check_mouse_contrasts(sheets["Mouse_arrays"], effects)
    for name, frame in dict(program=programs, arrays=sheets["Mouse_arrays"],effects=effects,
                            paired_loci=sheets["Paired_loci"],tracks=sheets["Locus_tracks"]).items():
        frame.to_csv(destination/(name+".csv"), index=False)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=Path(os.environ.get("PANEL_WORKDIR", HERE.parents[1] / "panel_work")))
    cli.add_argument("--out-root", type=Path, help="Figure group directories are created below this path")
    cli.add_argument("--figure", choices=GROUPS)
    cli.add_argument("--panel", help="Select one letter within --figure")
    cli.add_argument("--rscript", default=os.environ.get("RSCRIPT") or shutil.which("Rscript"))
    args = cli.parse_args()
    if args.panel and not args.figure:
        cli.error("--panel requires --figure")
    if not args.rscript:
        cli.error("Supply --rscript, set RSCRIPT, or add Rscript to PATH.")
    root = args.archive.resolve()
    output = (args.out_root or root/"figures").resolve()
    with tempfile.TemporaryDirectory(prefix="native_panels_") as folder:
        tables = Path(folder)
        prepare_tables(root, tables)
        for group in ([args.figure] if args.figure else GROUPS):
            out = output/group/"panels"
            locus = root/"results"/"Figure5"/"source_data"
            subprocess.run([args.rscript,"--vanilla",str(HERE/"render_panels.R"),str(HERE),str(tables),
                            str(locus),str(out),"submission" if group == GROUPS[2] else group,args.panel.upper() if args.panel else "all"],
                           env={**os.environ,"LANGUAGE":"en", **({"LC_ALL":"English_United States.utf8","LANG":"English_United States.utf8"} if os.name == "nt" else {})}, check=True)


if __name__ == "__main__":
    main()
