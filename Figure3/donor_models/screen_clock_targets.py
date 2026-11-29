"""Intersect the complete donor-level clock-gene tests with the four candidate TF networks."""
from pathlib import Path
import os
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

TF = ["FOS","FOSB","JUND","JUNB"]
ST = ["L2/3 IT","L4 IT","L5 IT","L6 IT","L6 IT Car3","L5 ET","L5/6 NP","L6 CT","L6b"]
MODELS = ["all","omit_GSE190452","omit_Hodge","omit_HVS","omit_HBCC","age_by_cohort"]
THREE = [("DOC2A","L4 IT"),("DOC2A","L5 IT"),("RASAL1","L4 IT")]


def screen(results, membership):
    full = pd.read_table(results/"expression.tsv.gz").query("family=='clock'").copy()
    assert set(full.model)==set(MODELS) and set(full.subtype)==set(ST)
    assert not full.duplicated(["model","subtype","gene"]).any()
    for model,group in full.groupby("model"):
        assert len(group)==3922*9 and group.gene.nunique()==3922
        ok = group.p.notna()
        q = false_discovery_control(group.p.fillna(1))[ok]
        np.testing.assert_allclose(q,group.loc[ok,"q_joint"],rtol=1e-11,atol=1e-150)
        assert group.loc[~ok,["log2FC","q_joint"]].isna().all().all()
    mem = pd.read_table(membership)
    assert len(mem)==121 and mem.gene.is_unique and mem[TF].sum(axis=1).eq(mem.n_TFs).all()
    fits = full.loc[full.gene.isin(mem.gene),["gene","subtype","model","log2FC","p","q_joint"]].merge(
        mem[["gene",*TF,"n_TFs","combination"]],on="gene",validate="many_to_one")
    assert len(fits)==121*9*6
    fits["estimable"] = fits.p.notna()
    primary=fits.loc[fits.model.eq("all")].copy()
    positives=primary.loc[primary.q_joint.lt(.05)]
    nr=primary.groupby("gene").estimable.sum()
    assert nr.eq(9).sum()==110 and nr.eq(0).sum()==11
    assert (len(positives),positives.gene.nunique())==(64,32)
    status=fits.groupby(["gene","subtype"]).agg(n_available=("log2FC","count"),max_q=("q_joint","max"),
           min_log2FC=("log2FC","min"),max_log2FC=("log2FC","max")).reset_index()
    status["robust"]=(status.max_q.lt(.05)&status.min_log2FC.mul(status.max_log2FC).gt(0)).astype("boolean").mask(status.n_available.lt(6))
    assert set(status.loc[status.robust.fillna(False),["gene","subtype"]].itertuples(index=False,name=None))==set(THREE)
    cls=primary.merge(status,on=["gene","subtype"],validate="one_to_one")
    if (results/"primary_fit_diagnostics.tsv").is_file():
        diagnostics = pd.read_table(results/"primary_fit_diagnostics.tsv").query("in_F").copy()
        assert len(diagnostics)==32*9
        passed=dict(zip(zip(diagnostics.gene,diagnostics.subtype),diagnostics.fit_verified))
        flags=[k for k,v in passed.items() if not v]
        assert flags==[("TMEM155","L5 ET")]
        for frame in (fits,cls):
            frame["primary_fit_audit"]= [
                ("Not audited" if (g,st) not in passed else "Pass" if passed[(g,st)] else "FAIL: stored full deviance disagrees with recomputation")
                if m=="all" else "Not audited" for g,st,m in zip(frame.gene,frame.subtype,frame.model)]
        assert sum((cls.q_joint<.05)&(cls.primary_fit_audit=="Pass"))==63
    fits.to_csv(results/"target_six_models.tsv", sep="\t", index=False)
    cls.to_csv(results/"target_primary.tsv", sep="\t", index=False)

if __name__ == "__main__":
    screen(Path(os.environ["CLOCK_DATA_ROOT"])/"joint_exc_20261118/results",
           Path(os.environ["CLOCK_TF_MEMBERSHIP"]))
