"""Independently optimize the ordinary fixed-dispersion NB likelihood, including the null.

The original edgeR QL test uses additional quasi-likelihood estimation. This diagnostic
checks the ordinary NB likelihood component and its numerical optimization only.
"""
from pathlib import Path
import os
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit, xlogy
from scipy.stats import chi2

out=Path(os.environ["CLOCK_DATA_ROOT"]).expanduser().resolve()/'joint_exc_20261118/results/FOS_L5_ET'
root=out.parents[1]
counts=pd.read_table(out/"L5_ET_FOS_donor_summary.tsv")
md=pd.read_table(root/"results/donor_subtype_input.tsv").query("subtype=='L5 ET'").set_index("sample").loc[counts['sample']].reset_index()
np.testing.assert_array_equal(counts['case'],md['case'])
assert set(md.sex)=={"M","F"} and set(md.cohort)=={"GSE190452","HBCC","Hodge","HVS"}
X=np.column_stack([np.ones(len(md)),*(md.cohort==s for s in ['HBCC','Hodge','HVS']),md.age-md.age.mean(),md.sex=='M',md.region=='FRO',md.region=='MTG',md.schizophrenia,md.case]).astype(float)
assert np.linalg.matrix_rank(X)==10
offset=np.log(counts.library_size.to_numpy()*counts.TMM.to_numpy())
y=counts.FOS.to_numpy()
d=pd.read_table(out/"L5_ET_FOS_input_and_dispersion.tsv").iloc[0]
stages=pd.read_table(out/"L5_ET_FOS_actual_QL_stages.tsv").set_index("stage")
effective=stages.loc["final_full","effective_NB_dispersion"]
results=[]
for name,phi in [('QL_baseline',d.QL_NB_min),('QL_effective',effective),('LRT_default',d.tagwise)]:
    size=1/phi
    ll_sat=np.sum(xlogy(y,np.divide(y,y+size))-size*np.log1p(y/size))
    ll=[]
    for mode,Z in [("null",X[:,:-1]),("full",X)]:
        q,r=np.linalg.qr(Z)
        def fn(b):
            eta=offset+q@b-np.log(size)
            v=np.logaddexp(0,eta)
            return np.sum(size*v + y*np.logaddexp(0,-eta))
        def grad(b):
            eta=offset+q@b-np.log(size)
            return q.T@((y+size)*expit(eta)-y)
        def hess(b):
            eta=offset+q@b-np.log(size)
            return q.T@((y+size)[:,None]*(expit(eta)*expit(-eta))[:,None]*q)
        start=np.zeros(q.shape[1]);start[0]=np.log(sum(y)/sum(np.exp(offset)))*r[0,0]
        o=minimize(fn,start,jac=grad,hess=hess,method='trust-exact',options={'gtol':1e-9,'maxiter':2000})
        # A second start and independent BFGS solver check the reached objective.
        chk=minimize(fn,np.zeros(q.shape[1]),jac=grad,method='BFGS',options={'gtol':1e-8,'maxiter':2000})
        assert abs(o.fun-chk.fun)<1e-6 and np.max(np.abs(grad(o.x)))<1e-5
        b=np.linalg.solve(r,o.x)
        ll.append(-o.fun)
        dev=2*(ll_sat+o.fun)
        result=dict(dispersion_source=name,dispersion=phi,model=mode,n_donors=len(y),rank=len(b),
                    NB_residual_deviance=dev,unpenalized_case_log2FC=b[-1]/np.log(2) if mode=='full' else np.nan,
                    max_abs_QR_score=np.max(np.abs(grad(o.x))),solver_objective_difference=abs(chk.fun-o.fun))
        if mode=='full':
            lr=2*(ll[1]-ll[0]);result.update(LR=lr,LRT_p=chi2.sf(lr,1))
            if name!='QL_baseline':
                fitted=counts['QL_fitted' if name=='QL_effective' else 'NB_default_fitted'].to_numpy()
                eta=np.log(np.maximum(fitted,1e-300)/size)
                nll=np.sum(size*np.logaddexp(0,eta)+y*np.logaddexp(0,-eta))
                result['NB_deviance_at_original_full_fitted_means']=2*(ll_sat+nll)
                result['max_fitted_difference_full']=np.max(abs(np.exp(offset+q@o.x)-fitted))
        results.append(result)
report=pd.DataFrame(results)
report.to_csv(out/'L5_ET_FOS_NB_numerical_audit.tsv',sep='\t',index=False)
print(report.to_string(index=False))
