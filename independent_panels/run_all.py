"""Redraw Figures 1-4, S1 and S2, and the historical Figures 4 and 5, as individual panels."""
import argparse
import os
from pathlib import Path
import subprocess
import sys

from verify import HERE, composite_checksums, default_workdir, verify


JOBS = [
    "fig1_s1/render.py",
    "fig2/render_figure2.py",
    "fig2/render_s1_gene_atlases.py",
    "fig3_s2/run.py",
    "fig4_5/reproduce.py",
]


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        epilog=("Stage the analysis tables under WORKDIR/results and upstream scores, embeddings "
                "and the author-supplied Figure 1A artwork under WORKDIR/inputs. Generated panels "
                "are written to WORKDIR/figures/<figure>/panels. Pass --help to an individual "
                "entry point for input and selection options."))
    parser.add_argument("--workdir", type=Path, default=default_workdir(),
                        help="Analysis workspace (PANEL_WORKDIR or panel_work at the repository root)")
    parser.add_argument("--rscript", help="Rscript executable; defaults to RSCRIPT or PATH")
    args = parser.parse_args()
    workdir = args.workdir.resolve()
    if not workdir.is_dir():
        parser.error(f"Analysis workspace does not exist: {workdir}")
    env = dict(os.environ, PANEL_WORKDIR=str(workdir), PYTHONUTF8="1", PYTHONDONTWRITEBYTECODE="1")
    if args.rscript:
        env["RSCRIPT"] = args.rscript
    frozen = composite_checksums(workdir)
    for script in JOBS:
        subprocess.run([sys.executable, "-B", "-X", "utf8", str(HERE / script)], env=env, check=True)
    if composite_checksums(workdir) != frozen:
        raise RuntimeError("A protected composite figure changed while rendering individual panels")
    verify(workdir)


if __name__ == "__main__":
    main()
