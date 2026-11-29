"""Build clock-target edge tables from motif-pruned networks and frozen clock features."""
import os
from pathlib import Path
import pandas as pd

root = Path(os.environ["CLOCK_DATA_ROOT"])
families = pd.read_table(root / "tf_clock_20261117/provenance/fixed_gene_families.tsv")
inputs = {
    "Astrocytes": root / "astro_figure5_rerun/network/all_regulon_edges.tsv.gz",
    "Excitatory_Neurons": root / "tf_clock_20261117/network_Excitatory_Neurons/all_regulon_edges.tsv.gz",
}
edges, networks = [], []
for cell, path in inputs.items():
    targets = pd.read_table(path, usecols=["TF", "program", "target"]).query("TF != target").drop_duplicates()
    features = families.loc[families.cell_type.eq(cell) & families.family.eq("clock"), "gene"]
    clock_targets = targets.loc[targets.target.isin(features)].copy()
    clock_targets["cell_type"] = cell
    summary = targets[["TF","program"]].drop_duplicates().merge(
        clock_targets.groupby(["TF", "program"]).target.nunique().rename("n_clock_targets").reset_index(),
        on=["TF","program"], how="left",
    )
    summary["cell_type"] = cell
    summary["n_clock_targets"] = summary.n_clock_targets.fillna(0).astype(int)
    networks.append(summary)
    edges.append(clock_targets)
out = root / "clock_target_enrichment/networks"
out.mkdir(parents=True, exist_ok=True)
pd.concat(edges, ignore_index=True).to_csv(out/"TF_clock_edges_complete.tsv.gz",sep="\t",index=False)
pd.concat(networks, ignore_index=True).to_csv(out/"TF_evidence_complete.tsv",sep="\t",index=False)
