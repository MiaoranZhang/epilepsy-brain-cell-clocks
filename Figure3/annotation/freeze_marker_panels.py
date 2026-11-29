"""Freeze the marker genes assayed in the published cortical subclass review.

Marker evidence and recovery use the distinct gene symbols in the study inventory.
Human cortical references: Hodge et al. (2019), Fang et al. (2022), Wei et al. (2025).
This list records assay inputs; subclass assignments use joint cluster profiles and source annotations.
"""
import os
from pathlib import Path

import pandas as pd


MARKER_GENES = """
ABO ADARB2 AGTR1 ALDH1L1 AQP4 C1QL3 C1R CALB1 CAR3 CARM1P1 CBLN1 CBLN3 CCN2 CD163 CHAT
CLDN5 COL22A1 COL5A2 CRABP1 CSPG4 CTGF CUX2 CXCL14 DAPK2 DBH DCSTAMP DCX DDC DLX1 DOCK8
DRD1 DRD2 EFTUD1P1 ESR1 F13A1 FAM84B FEV FEZF2 FGF10 FILIP1L FLT1 FOLH1B FOXG1 FOXJ1
FOXP1 FOXP2 FREM3 GABRA6 GAD1 GAD2 GALNTL6 GJA1 GLP2R GPR88 HCRT HDC IL15 IL26 LAMP5
LHX6 LINC00507 LTK MAP2 MBP MOG MRC1 MYH11 NEUROD1 NPTX1 NPY NRGN OR2T8 PCDH8 PCP2 PCP4
PDGFRA PDGFRB PECAM1 PLP1 PMCH PNMT PVALB RBFOX3 RELN RGS9 RIT2 RORB SCN4B SCUBE1 SEMA3E
SKOR2 SLC17A6 SLC17A7 SLC17A8 SLC18A2 SLC18A3 SLC1A2 SLC32A1 SLC5A7 SLC6A3 SLC6A5 SNAP25
SOX10 SOX6 SST STMN2 SYP TH THEMIS TMEM200A TPH2 TTC12 TUBB3 TWIST2 TYROBP VIP
""".split()

if __name__ == "__main__":
    base = Path(os.environ["CLOCK_DATA_ROOT"]).expanduser().resolve()
    output = base/"pooled_JUND_author_Exc_20261117"/"exc_annotation_20261118"/"provenance"
    output.mkdir(exist_ok=True, parents=True)
    pd.DataFrame({"gene": MARKER_GENES}).to_csv(
        output/"requested_marker_inventory.tsv", sep="\t", index=False
    )
