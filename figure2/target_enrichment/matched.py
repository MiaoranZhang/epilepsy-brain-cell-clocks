import numpy as np
from scipy.stats import hypergeom
COV=[m+'_'+c for c in ['GSE190452','Hodge'] for m in ['mean_log1p','detection']]
def strata(frame, limit, use_degree=True):
    # Partition within exact target in-degree using ranks of the four covariates.
    # Ties in a splitting covariate stay together. DE labels never enter partitioning.
    rank = frame[COV].rank(pct=True).to_numpy()
    lab = np.zeros(len(frame), dtype=int)
    leaves = []
    def split(indices):
        if len(indices) > limit:
            vals = rank[indices]
            for dim in np.argsort(-np.var(vals, axis=0), kind="stable"):
                order = np.argsort(vals[:,dim], kind="stable")
                gaps = np.flatnonzero(np.diff(vals[order,dim]) > 0) + 1
                if len(gaps):
                    middle = gaps[np.argmin(abs(gaps - len(order) / 2))]
                    split(indices[order[:middle]])
                    split(indices[order[middle:]])
                    return
        leaves.append(indices)
    deg = frame.in_degree.to_numpy() if use_degree else np.zeros(len(frame))
    for d in np.unique(deg):
        split(np.flatnonzero(deg == d))
    for i, indices in enumerate(leaves):
        lab[indices] = i
    return lab

def conditional(frame, mask, col):
    # Within each stratum, draw exactly the TF's number of targets without replacement.
    # Convolution gives the exact distribution of the total positive count under this null.
    s = frame[col].to_numpy()
    n = np.bincount(s)
    hit = frame.hit.to_numpy(dtype=bool)
    h = np.bincount(s[hit], minlength=len(n))
    k = np.bincount(s[mask], minlength=len(n))
    expected = np.sum(k * h / np.maximum(1,n))
    actual = int(np.sum(hit & mask))
    dist = np.array([1.])
    offset = 0
    for i in np.flatnonzero(k):
        lo = max(0, k[i]+h[i]-n[i])
        hi = min(k[i],h[i])
        offset += lo
        if hi > lo:
            mass = hypergeom.pmf(np.arange(lo,hi+1), n[i], h[i], k[i])
            dist = np.convolve(dist, mass / mass.sum())
    p = dist[max(0,actual-offset):].sum()
    assert offset <= actual <= offset+len(dist)-1 and np.isclose(dist.sum(),1)
    assert np.isclose(np.arange(offset,offset+len(dist)) @ dist, expected)
    weights = (k / np.maximum(1,n))[s]
    # Difference in observed versus expected covariate means, standardized on background.
    std = frame[COV].std(ddof=0).to_numpy()
    if mask.any():
        dif = (frame.loc[mask,COV].mean().to_numpy()-np.average(frame[COV],axis=0,weights=weights))/std
    else:
        dif = np.full(len(COV),np.nan)
    return expected, float(np.clip(p,0,1)), dif
