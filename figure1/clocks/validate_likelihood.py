"""Numerical audit of the same random-intercept likelihood (not another hypothesis test).
For donor-constant covariates, within-donor sum of squares and donor sums are exact
sufficient statistics for the full cell-level Gaussian likelihood. They are not OLS
on donor means. Compare the optimum and disease coefficient to statsmodels outputs.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
import numpy as np,pandas as pd
from scipy.optimize import minimize_scalar
from patsy import dmatrix
P=(Path(os.environ['CLOCK_DATA_ROOT']) / 'singlecell_mixedlm_20261115');T=P/'tables'
rows=[]
for cohort in ['Hodge','GSE190452']:
    data=pd.read_csv(T/f'{cohort}_cells.csv.gz')
    r=pd.read_csv(T/f'{cohort}_mixedlm_results.csv')
    r=r[r.family.eq('major_class')&r.status.eq('estimated')]
    for _,a in r.iterrows():
        d=data[data.cell_type.eq(a.label)]
        if cohort=='HBCC':d=d[d.case.eq(1)|d.disease.eq(a.reference)]
        groups=d.groupby('donor',sort=True);g=groups.first()
        g['mean']=groups.clock_age.mean();g['n']=groups.size()
        W=float(groups.clock_age.apply(lambda y:float(((y-y.mean())**2).sum())).sum())
        rhs=a.formula.split('~')[1];xx=dmatrix(rhs,g,return_type='dataframe');X=xx.to_numpy()
        n=g.n.to_numpy();y=g['mean'].to_numpy();N=n.sum();p=X.shape[1]
        df=N-p if a.estimator=='REML' else N
        def objective(lam,full=False):
            w=n/(1+n*lam);A=X.T@(w[:,None]*X)
            b=np.linalg.solve(A,X.T@(w*y));Q=W+np.sum(w*(y-X@b)**2)
            s=Q/df;val=.5*(df*np.log(s)+np.log1p(n*lam).sum())
            if a.estimator=='REML':val+=.5*np.linalg.slogdet(A)[1]
            return (val,b,s) if full else val
        grid=np.linspace(-30,18,193);vals=[objective(np.exp(z)) for z in grid]
        candidates=[(objective(0),0.),(vals[0],np.exp(grid[0])),(vals[-1],np.exp(grid[-1]))]
        for i in range(1,len(grid)-1):
            if vals[i]<vals[i-1] and vals[i]<vals[i+1]:
                fit=minimize_scalar(lambda z:objective(np.exp(z)),bounds=(grid[i-1],grid[i+1]),method='bounded',options={'xatol':1e-10})
                candidates.append((fit.fun,np.exp(fit.x)))
        _,lam=min(candidates,key=lambda t:t[0])
        val,b,s=objective(lam,True)
        current=a.donor_variance/a.residual_variance
        rows.append(dict(cohort=cohort,model=a.model,estimator=a.estimator,reference=a.reference,label=a.label,
            model_donor_variance=a.donor_variance,verified_donor_variance=lam*s,
            model_effect=a.effect,verified_effect=b[xx.columns.get_loc('case')],
            absolute_effect_error=abs(a.effect-b[xx.columns.get_loc('case')]),
            objective_improvement=objective(current)-val,donor_residual_df=len(g)-p))
v=pd.DataFrame(rows);v.to_csv(T/'independent_likelihood_audit.csv',index=False)
print(v.nlargest(12,'objective_improvement').to_string(index=False))
print('max effect error',v.absolute_effect_error.max())
