"""Download public source files used by the mouse perturbation, promoter and human occupancy analyses."""
import gzip
import os
from pathlib import Path
import shutil
from urllib.request import urlopen
from uuid import uuid4

base = Path(os.environ["CLOCK_DATA_ROOT"]).expanduser().resolve() / "figure4"
geo = "https://ftp.ncbi.nlm.nih.gov/geo"
mouse = base / "mouse_perturbation" / "public"
human = base / "occupancy"

def fetch(url, path):
    if path.exists():
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + "." + uuid4().hex + ".part")
    try:
        with urlopen(url, timeout=120) as source, temporary.open("wb") as target:
            shutil.copyfileobj(source, target)
        if path.suffix == ".gz":
            with gzip.open(temporary, "rb") as stream:
                while stream.read(1024 * 1024):
                    pass
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)

fetch(geo + "/series/GSE60nnn/GSE60049/matrix/GSE60049_series_matrix.txt.gz", mouse / "GSE60049_series_matrix.txt.gz")
fetch(geo + "/platforms/GPL1nnn/GPL1261/annot/GPL1261.annot.gz", mouse / "GPL1261.annot.gz")
fetch("https://hgdownload.soe.ucsc.edu/goldenPath/mm9/database/refGene.txt.gz", mouse / "mm9_refGene.txt.gz")
soft = mouse / "GSE60192_family.soft.gz"
fetch(geo + "/series/GSE60nnn/GSE60192/soft/" + soft.name, soft)
with gzip.open(soft, "rt") as source:
    for line in source:
        if line.startswith("!Sample_supplementary_file") and line.strip().endswith("_peaks.bed.gz"):
            url = line.partition(" = ")[2].strip().replace("ftp://", "https://")
            name = url.rsplit("/", 1)[1]
            if "_CFOS_" in name or "_FOSB_" in name:
                fetch(url, mouse / name)

series = geo + "/series/GSE292nnn/GSE292529/"
fetch(series + "soft/GSE292529_family.soft.gz", human / "GSE292529_family.soft.gz")
fetch(series + "suppl/GSE292529_consensus_peaks.FOS.hg38.bed.gz", human / "consensus_FOS.bed.gz")
ncrm5 = "GSE292529_NCRM5_FOSHuvsCh_Peaks.bed.gz"
fetch(series + "suppl/" + ncrm5, human / ncrm5)
contact = "GSM3106832_cortical.cutoff.5.washU.txt.gz"
fetch(geo + "/samples/GSM3106nnn/GSM3106832/suppl/" + contact, human / contact)
fetch("https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz",
      human / "hg19ToHg38.over.chain.gz")
# Malik et al. supplementary table 2 is the source for the B1/B2-to-GEO array cross-check.
# Save NIHMS653111-supplement-Supplementary_Table_2.xlsx from PMC4297619 as
# CLOCK_DATA_ROOT/figure4/mouse_promoter/Supplementary_Table_2.xlsx for verify_supplement.py.

