import os
from pathlib import Path
import xml.etree.ElementTree as ET
import pandas as pd
R=Path(os.environ["CLOCK_DATA_ROOT"])/"age_gap_cohorts"

def get_hodge_clinical():
    for t in ET.parse(R/"Hodge/paper.xml").findall(".//table"):
        if t.findall(".//tr") and {"Specimen ID", "Age", "Sex", "Reason for Surgery"} <= {" ".join(cell.itertext()).strip() for cell in t.findall(".//tr")[0]}:
            rows=[[" ".join(x.itertext()) for x in row] for row in t.findall(".//tr")]
            m=pd.DataFrame(rows[1:],columns=rows[0])
            m=m.rename(columns={"Specimen ID":"donor","Age":"age","Sex":"sex","Reason for Surgery":"indication"})
            m["case"]=m.indication.str.contains("epilepsy",case=False).astype(int)
            m["age"]=pd.to_numeric(m.age)
            assert len(m)==8 and m.case.sum()==4
            return m
    raise KeyError("Hodge donor table")
