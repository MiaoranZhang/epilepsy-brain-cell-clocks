"""Validate individual PDF/PNG panels and generate an index of their checksums."""
import argparse
from collections import Counter
import csv
import hashlib
import os
from pathlib import Path
import re

import fitz
from PIL import Image


HERE = Path(__file__).resolve().parent
GROUPS = {
    "Figure1": ("ABCDEFGHIJ", "fig1_s1/render.py"),
    "Figure2": ("ABCDEFG", "fig2/render_figure2.py"),
    "Figure3": ("ABCDEFG", "fig3_s2/run.py"),
    "Figure4_submission": ("ABCDEFGH", "fig4_5/reproduce.py"),
    "FigureS1": ("ABCD", "fig1_s1/render.py"),
    "FigureS2": ("ABCDE", "fig3_s2/run.py"),
    "Figure4": ("ABCDE", "fig4_5/reproduce.py"),
    "Figure5": ("ABCD", "fig4_5/reproduce.py"),
}


def default_workdir():
    return Path(os.environ.get("PANEL_WORKDIR", HERE.parent / "panel_work")).resolve()


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def composite_checksums(workdir):
    """Only read existing top-level figure files; composites are optional inputs."""
    checksums = {}
    for group in GROUPS:
        folder = workdir / "figures" / group
        for path in sorted([*folder.glob("*.pdf"), *folder.glob("*.png")]):
            checksums[path] = sha256(path)
    return checksums


def tokens(page):
    return Counter(re.findall(r"\w+", " ".join(word[4] for word in page.get_text("words"))))


def verify(workdir):
    figures = workdir / "figures"
    rows = []

    def record(group, panel, path, n_pages, origin, script):
        rows.append([group, panel, origin, path.relative_to(workdir).as_posix(),
                     n_pages, script, sha256(path)])

    for group, (letters, script) in GROUPS.items():
        name = "Figure4" if group == "Figure4_submission" else group
        folder = figures / group / "panels"
        words = Counter()
        for letter in letters:
            pdf = folder / f"{name}{letter}.pdf"
            png = pdf.with_suffix(".png")
            with fitz.open(pdf) as doc:
                if len(doc) != 1 or not any(w[4] == letter for w in doc[0].get_text("words")):
                    raise ValueError(f"Invalid panel page or missing panel label: {pdf}")
                words.update(tokens(doc[0]))
            with Image.open(png) as image:
                if image.width <= 300 or image.height <= 150:
                    raise ValueError(f"Unexpected resolution: {png}")
                image.verify()
            origin = "Author artwork" if (group, letter) == ("Figure1", "A") else "Data-driven panel"
            for path in (pdf, png):
                record(group, letter, path, 1, origin, script)
        if group in ("Figure4", "Figure5", "Figure4_submission"):
            name = "Figure4_5_combined" if group == "Figure4_submission" else group
            reference = figures / group / (name + ".pdf")
            if reference.is_file():
                with fitz.open(reference) as doc:
                    if len(doc) != 1 or tokens(doc[0]) != words:
                        raise ValueError(f"Panel text or numeric labels differ from {reference}")

    maps = sorted((figures / "FigureS1" / "panels" / "gene_atlases").glob("*.pdf"))
    if len(maps) != 2 or {p.name.split("_")[0] for p in maps} != {"GSE190452", "Hodge"}:
        raise ValueError("Expected one gene atlas for GSE190452 and one for Hodge")
    for path in maps:
        with fitz.open(path) as doc:
            if len(doc) != 8 or not all(page.get_text().strip() for page in doc):
                raise ValueError(f"Expected an eight-page gene atlas: {path}")
        record("FigureS1", path.name.split("_")[0], path, 8, "Sample-level gene atlas",
               "fig2/render_s1_gene_atlases.py")
    index = figures / "panel_index.tsv"
    with index.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["figure", "panel_or_cohort", "source", "relative_path", "pages",
                         "entry_point", "sha256"])
        writer.writerows(rows)
    print(f"Verified 50 individual PDF/PNG panels and two eight-page gene atlases. Index: {index}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workdir", type=Path, default=default_workdir())
    verify(parser.parse_args().workdir.resolve())
