"""Aggregate the exact full-nuclei MAST input once per biological sample."""
import argparse
import gzip
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread
from threadpoolctl import threadpool_limits


COHORTS = ["GSE190452", "Hodge"]
CELL = "Excitatory_Neurons"


def resolve_samples(root, cohort, nuclei):
    grouping = nuclei.groupby("donor", sort=False)
    assert nuclei.cell_id.is_unique and not nuclei[["donor", "case"]].isna().any().any()
    assert grouping.case.nunique().eq(1).all()
    tab = grouping.agg(case=("case", "first"), n_nuclei=("cell_id", "size")).rename_axis("sample_id")
    if cohort == "GSE190452":
        clinical = pd.read_table(root / "GSE190452_user_confirmed_20261115/GSE190452_clinical_USER_CONFIRMED.tsv")
        clinical = clinical.set_index("geo_accession", verify_integrity=True).loc[tab.index]
        assert (clinical.donor_id.to_numpy() == tab.index.to_numpy()).all()
        assert clinical.paper_subject_id_adopted.is_unique and clinical.sample_alias.is_unique
        assert np.array_equal(clinical.case, tab.case)
        assert nuclei.cell_id.str.split("__", n=1).str[0].eq(nuclei.donor).all()
        tab["sample_label"] = clinical.sample_alias
        tab["sample_unit"] = "GEO sample (GSM)"
    else:
        path = root / "age_gap_cohorts/Hodge/human_MTG_2018-06-14_samples-columns.csv"
        original = pd.read_csv(path, usecols=["sample_name", "sample_id", "sample_type", "donor",
                                               "class", "brain_region"]).set_index("sample_name", verify_integrity=True)
        selected = original.loc[nuclei.cell_id]
        assert original.sample_id.is_unique and selected.sample_type.eq("Nuclei").all()
        assert set(nuclei.cell_id) == set(original.index[original["class"].eq("Glutamatergic")])
        assert selected.brain_region.eq("MTG").all() and np.array_equal(selected.donor, nuclei.donor)
        tab["sample_label"] = tab.index
        tab["sample_unit"] = "MTG donor (Allen donor ID)"
    tab = tab.reset_index().sort_values(["case", "sample_label"], kind="stable").reset_index(drop=True)
    tab.insert(0, "cohort", cohort)
    tab.insert(1, "plot_column", np.arange(1, len(tab) + 1))
    tab["group"] = tab.case.map({0: "Control", 1: "Epilepsy"})
    assert tab["group"].value_counts().to_dict() == {"Control": 4, "Epilepsy": 4}
    return tab[["cohort", "plot_column", "group", "sample_id", "sample_label", "sample_unit", "n_nuclei"]]


def summarize(root, out):
    results = root / "clock_target_enrichment/screen_from_fits/Figure2_all_fixed_genes.tsv.gz"
    fitted = pd.read_table(results).query("cell_type == @CELL and family == 'clock' and coef_rep").copy()
    fitted = fitted.set_index("gene", verify_integrity=True).sort_values("coef_GSE190452", ascending=False, kind="stable")
    full_dir = root / "full_nuclei_fig123_20261123/results"
    assert len(fitted) == 559
    manifests = []
    for co in COHORTS:
        path = root / "tf_clock_20261117/data" / f"{co}_{CELL}"
        nuclei = pd.read_table(path / "cells.tsv")
        key = resolve_samples(root, co, nuclei)
        manifests.append(key)
        fit = pd.read_table(full_dir / f"MAST_{co}_{CELL}.tsv").query("family == 'clock'").set_index("gene")
        np.testing.assert_allclose(fitted[f"coef_{co}"], fit.loc[fitted.index, "coef"])
        np.testing.assert_allclose(fitted[f"q_family_{co}"], fit.loc[fitted.index, "q_family"], rtol=1e-9, atol=1e-300)
        gene_ids = pd.Index(pd.read_table(path / "genes.tsv").gene)
        ix = gene_ids.get_indexer(fitted.index)
        assert gene_ids.is_unique and (ix >= 0).all()
        with gzip.open(path / "expression.mtx.gz", "rb") as handle, threadpool_limits(limits=4):
            raw = mmread(handle).tocsr()
        assert raw.shape == (len(gene_ids), len(nuclei))
        expr = raw[ix].astype(np.float64)
        del raw
        assert np.isfinite(expr.data).all() and (expr.data >= 0).all()
        sample_ids = pd.Index(key.sample_id)
        codes = sample_ids.get_indexer(nuclei.donor)
        assert np.all(codes >= 0) and len(codes) == key.n_nuclei.sum()
        membership = sparse.csr_matrix((np.ones(len(codes)), (np.arange(len(codes)), codes)),
                                       shape=(len(codes), len(sample_ids)))
        counts = np.asarray(membership.sum(axis=0)).ravel()
        np.testing.assert_array_equal(counts, key.n_nuclei)
        averages = (expr @ membership).toarray() / counts
        tab = pd.DataFrame(averages, index=fitted.index, columns=sample_ids)
        center = averages.mean(axis=1, keepdims=True)
        sd = averages.std(axis=1, ddof=1, keepdims=True)
        varies = np.ptp(averages, axis=1) > 0
        z = np.divide(averages - center, sd, out=np.zeros_like(averages), where=varies[:, None])
        np.testing.assert_allclose(z[varies].mean(axis=1), 0, atol=1e-12)
        np.testing.assert_allclose(z[varies].std(axis=1, ddof=1), 1, atol=1e-12)
        assert np.isfinite(z).all() and np.max(np.abs(z)) < 2.5
        tab.to_csv(out / f"{co}_sample_mean_log1p_CP10K.csv", encoding="utf-8-sig")
        pd.DataFrame(z, index=fitted.index, columns=sample_ids).to_csv(
            out / f"{co}_sample_z.csv", encoding="utf-8-sig")
        print(co, len(nuclei), "nuclei;", len(key), "samples; constant rows",
              int((~varies).sum()), "; z range", z.min(), z.max(), flush=True)
    pd.concat(manifests, ignore_index=True).to_csv(out / "sample_manifest.csv", index=False, encoding="utf-8-sig")
    fitted.to_csv(out / "gene_statistics.csv", encoding="utf-8-sig")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=Path(os.environ['CLOCK_DATA_ROOT']))
    parser.add_argument("--out", type=Path, default=Path.cwd() / "sample_means_rebuild")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    summarize(args.root, args.out)
