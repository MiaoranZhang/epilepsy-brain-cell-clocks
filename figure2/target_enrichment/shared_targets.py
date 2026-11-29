import pandas as pd
from locations import OUTPUT as HERE, FROZEN_NETWORK

RESULTS = HERE / "screen_from_fits"
FACTORS = ("FOS", "FOSB", "JUND", "JUNB")

def four_tf_data():
    tfs = list(FACTORS)
    genes = pd.read_table(RESULTS / "Figure2_all_fixed_genes.tsv.gz")
    genes = genes.query("cell_type == 'Excitatory_Neurons' and family == 'clock'").set_index("gene")
    coef_cols = ["coef_GSE190452", "coef_Hodge"]
    qcols = ["q_family_GSE190452", "q_family_Hodge"]
    positive_or_negative_same = genes.coef_GSE190452.mul(genes.coef_Hodge).gt(0)
    concordant = genes[qcols].lt(.05).all(axis=1) & positive_or_negative_same
    assert genes.index.is_unique and concordant.eq(genes.coef_rep).all()
    genes = genes.loc[concordant, [*coef_cols, *qcols]]

    net_source = FROZEN_NETWORK / "TF_clock_edges_complete.tsv.gz"
    net = pd.read_table(net_source, usecols=["cell_type", "TF", "target"])
    net = net.loc[net.cell_type.eq("Excitatory_Neurons") & net.TF.isin(tfs) & net.target.isin(genes.index)]
    hits = pd.read_table(RESULTS / "Figure2_network_hit_membership.tsv.gz")
    hits = hits.loc[hits.cell_type.eq("Excitatory_Neurons") & hits.contrast.eq("coef") & hits.TF.isin(tfs)]
    assert not net.duplicated(["TF", "target"]).any() and not hits.duplicated(["TF", "gene"]).any()
    assert set(zip(net.TF, net.target)) == set(zip(hits.TF, hits.gene))

    membership = pd.crosstab(hits.gene, hits.TF)[tfs].astype(bool)
    regulators = pd.read_table(HERE / "tables" / "72_TF_main_enrichment.tsv").set_index("TF")
    assert set(regulators.query("candidate and main_q < 0.05").index) == set(tfs)
    assert membership.sum().eq(regulators.loc[tfs, "hits"]).all()
    union = membership.join(genes, validate="one_to_one")
    union["n_TFs"] = membership.sum(axis=1)
    union["combination"] = membership.apply(lambda r: "|".join(r.index[r]), axis=1)
    shared = union.loc[union.n_TFs.eq(len(tfs))].copy()
    shared["mean_coefficient"] = shared[coef_cols].mean(axis=1)
    shared = shared.reset_index().sort_values(["mean_coefficient", "gene"]).set_index("gene")
    groups = union.groupby(["combination", *tfs, "n_TFs"], as_index=False).size()
    groups = groups.rename(columns={"size": "exclusive_count"}).sort_values(
        ["exclusive_count", "n_TFs", "combination"], ascending=[False, False, True]
    )
    assert len(union) == 121 and len(shared) == 22 and len(groups) == 14
    assert "DOC2A" in union.index and "DOC2A" not in shared.index
    assert groups.exclusive_count.sum() == len(union)
    source = HERE / "source_data"
    source.mkdir(exist_ok=True)
    union.to_csv(source / "F_four_TF_union_membership.tsv", sep="\t")
    shared.to_csv(source / "F_shared_membership.tsv", sep="\t")
    groups.to_csv(source / "F_four_TF_intersection_counts.tsv", sep="\t", index=False)
    return groups, shared

if __name__ == "__main__":
    four_tf_data()
