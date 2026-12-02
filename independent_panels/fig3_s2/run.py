"""Reproduce selected Figure 3 and S2 panels on independent PDF and PNG devices."""
from argparse import ArgumentParser
from pathlib import Path
import os
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parent
PANELS = [f"3{x}" for x in "ABCDEFG"] + [f"S2{x}" for x in "ABCDE"]
DEFAULT_ARCHIVE = Path(os.environ.get("PANEL_WORKDIR", HERE.parents[1] / "panel_work"))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=DEFAULT_ARCHIVE)
    parser.add_argument("--nuclei", type=Path, help="Path to all_nuclei_umap.csv.gz")
    parser.add_argument("--rscript", help="R with data.table, R.utils, scattermore and ggplot2 installed")
    parser.add_argument("panels", nargs="*", help="Optional subset, e.g. 3A 3F S2E")
    args = parser.parse_args()
    archive = args.archive.resolve()
    nuclei = args.nuclei or (archive/"inputs/joint_excitatory/all_nuclei_umap.csv.gz")
    selected = args.panels or PANELS
    if set(selected) - set(PANELS):
        parser.error(f"Available panels: {', '.join(PANELS)}")
    if set(selected).intersection(("3A","3B","3C")) and not nuclei.is_file():
        parser.error("The joint embedding is missing. Supply --nuclei with its path.")
    rscript = args.rscript or os.environ.get("RSCRIPT") or shutil.which("Rscript")
    env = os.environ.copy()
    if os.name == "nt":
        for key in ("LANG","LC_CTYPE","LC_ALL"):
            env[key] = ".UTF-8"
    for name, group in (("umap_clusters.R",("3A","3B")),
                        ("cohort_and_markers.R",("3C","3D")),
                        ("whole_class_and_detection.R",("S2A","S2B"))):
        requested = [p for p in group if p in selected]
        if requested:
            if not rscript:
                parser.error("Provide --rscript for R-based panels.")
            subprocess.run([rscript,"--vanilla",str(HERE/name),str(nuclei),str(archive),",".join(requested)],
                           env=env,check=True)
    sys.dont_write_bytecode = True
    if set(selected).intersection(("3E","3F","3G")):
        from predicted_targets import draw
        draw(archive,selected)
    if set(selected).intersection(("S2C","S2D","S2E")):
        from donor_diagnostics import draw
        draw(archive,selected)


if __name__=="__main__":
    main()
