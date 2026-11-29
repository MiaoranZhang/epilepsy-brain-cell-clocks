"""Return margins behind the observed and expected counts in Figure 2D."""
def margin_table(pool, mask, factor):
    part = pool[["main", "in_degree", "hit"]].copy()
    part["target"] = mask
    part["observed"] = part["hit"] & part["target"]
    margins = part.groupby("main", as_index=False).agg(
        in_degree=("in_degree", "first"), N_s=("hit", "size"), K_s=("hit", "sum"),
        n_s=("target", "sum"), observed=("observed", "sum"))
    margins = margins.rename(columns={"main":"stratum"})
    margins.insert(0, "TF", factor)
    margins["expected"] = margins.n_s * margins.K_s / margins.N_s
    return margins
