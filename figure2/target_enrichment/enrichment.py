import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control
from locations import OUTPUT as HERE, RESULTS, FROZEN_NETWORK
from matched import COV, conditional, strata
from stratum_audit import margin_table

CELL = "Excitatory_Neurons"
COHORTS = ("GSE190452", "Hodge")
FACTORS = ("FOS", "FOSB", "JUND", "JUNB")

def primary_enrichment():
    fixed = pd.read_table(HERE / "screen_from_fits/Figure2_all_fixed_genes.tsv.gz")
    fixed = fixed.loc[fixed.cell_type.eq(CELL)]
    tf_de = fixed.loc[fixed.family.eq("TF")].set_index("gene").coef_rep
    clock = fixed.loc[fixed.family.eq("clock")].dropna(
        subset=[f"{key}_{cohort}" for key in ["q_family", "coef"] for cohort in COHORTS])
    universe = clock.set_index("gene")[["coef_rep"]].rename(columns={"coef_rep":"hit"})
    for cohort in COHORTS:
        control = pd.read_table(RESULTS / f"control_{cohort}_{CELL}.tsv", usecols=["gene","mean_log1p","detection"])
        universe = universe.join(control.set_index("gene").add_suffix("_"+cohort), how="inner",validate="one_to_one")
    edges = pd.read_table(FROZEN_NETWORK / "TF_clock_edges_complete.tsv.gz", usecols=["cell_type","TF","target"])
    edges = edges.loc[edges.cell_type.eq(CELL), ["TF","target"]].drop_duplicates()
    networks = pd.read_table(FROZEN_NETWORK / "TF_evidence_complete.tsv",usecols=["cell_type","TF","n_clock_targets"])
    networks = networks.loc[networks.cell_type.eq(CELL)].set_index("TF")
    degree = edges.groupby("target").TF.nunique().rename("in_degree")
    universe = universe.join(degree, how="inner",validate="one_to_one").sort_index()
    assert networks.index.is_unique and len(networks) == 72 and len(universe) == 1445
    assert np.isfinite(universe[COV]).all().all()
    # Match the original primary analysis: exact target in-degree, leaf limit 24.
    # Compute strata once; exclude the TF itself when testing each network.
    universe["main"] = strata(universe, 24, use_degree=True)
    stats = []
    margins = []
    for tf, size in networks.n_clock_targets.items():
        targets = edges.loc[edges.TF.eq(tf), "target"]
        assert len(targets) == size
        pool = universe.drop(index=tf, errors="ignore")
        mask = pool.index.isin(targets)
        hits = int((mask & pool.hit).sum())
        expected, p_value, _ = conditional(pool, mask, "main")
        if tf in FACTORS:
            by_stratum = margin_table(pool, mask, tf)
            assert by_stratum.observed.sum() == hits
            assert np.isclose(by_stratum.expected.sum(), expected)
            margins.append(by_stratum)
        stats.append({"TF":tf, "candidate":bool(tf_de.get(tf,False) and hits>0), "hits":hits,
                      "tested":int(mask.sum()), "main_expected":expected,
                      "fold":hits/expected if expected else np.nan, "main_p":p_value})
    all_tf = pd.DataFrame(stats)
    all_tf["main_q"] = false_discovery_control(all_tf.main_p.to_numpy(), method="bh")
    all_tf = all_tf.sort_values(["main_q","main_p","TF"])
    linked = all_tf.loc[all_tf.candidate].drop(columns="candidate")
    assert len(linked) == 11 and set(linked.loc[linked.main_q.lt(.05),"TF"]) == set(FACTORS)
    out = HERE / "tables"
    out.mkdir(exist_ok=True)
    pd.concat(margins, ignore_index=True).to_csv(out / "D_stratum_counts.tsv", sep="\t", index=False)
    all_tf.to_csv(out / "72_TF_main_enrichment.tsv", sep="\t", index=False)
    linked.to_csv(out / "11_linked_TF_enrichment.tsv", sep="\t", index=False)
    return linked.reset_index(drop=True)

if __name__ == "__main__":
    primary_enrichment()
