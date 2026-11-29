"""Paper-Methods reconstruction: single-cell age residual ~ covariates + (1|donor).
Author public code confirms five-fold means; disease model fitting code was absent.
Primary estimation: statsmodels MixedLM default REML and normal/Wald inference.
No cell/gene-count filtering. All tested families and models are saved before fits.
"""
import os
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:
    os.environ[k]='1'
from pathlib import Path
import sys,json,time,warnings,hashlib
import numpy as np
import pandas as pd
import statsmodels,statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
from scipy.optimize import minimize_scalar
from scipy.stats import norm
P=Path(os.environ['CLOCK_DATA_ROOT']);O=P/'singlecell_mixedlm_20261115';T=O/'tables'
CTS=['Astrocytes','Excitatory_Neurons','Inhibitory_Neurons','Microglia','OPCs','Oligodendrocytes']

def profile_start(model,reml):
    """Exact random-intercept likelihood supplies a stable starting variance.
    Uses all within-donor variation, not donor-mean OLS. Covariates are donor-constant.
    """
    xs=[];ys=[];ns=[];within=0.
    for inds in model.row_indices.values():
        x=model.exog[inds];y=model.endog[inds]
        assert np.allclose(x,x[0]),'covariates must be donor-constant for this numerical audit'
        xs.append(x[0]);ys.append(y.mean());ns.append(len(y));within+=float(((y-y.mean())**2).sum())
    x=np.asarray(xs);y=np.asarray(ys);n=np.asarray(ns);df=n.sum()-x.shape[1] if reml else n.sum()
    def objective(lam):
        w=n/(1+n*lam);a=x.T@(w[:,None]*x);b=np.linalg.solve(a,x.T@(w*y))
        ss=(within+np.sum(w*(y-x@b)**2))/df
        value=.5*(df*np.log(ss)+np.log1p(n*lam).sum())
        if reml:value+=.5*np.linalg.slogdet(a)[1]
        return value
    # Small-donor likelihoods can have an interior optimum AND a boundary optimum.
    # Search all grid-local minima, not a single assumed-unimodal interval.
    grid=np.linspace(-28,16,177);values=np.array([objective(np.exp(z)) for z in grid])
    candidates=[(objective(0),0.),(values[0],np.exp(grid[0])),(values[-1],np.exp(grid[-1]))]
    for i in range(1,len(grid)-1):
        if values[i]<values[i-1] and values[i]<values[i+1]:
            best=minimize_scalar(lambda z:objective(np.exp(z)),bounds=(grid[i-1],grid[i+1]),method='bounded',options={'xatol':1e-10})
            candidates.append((best.fun,np.exp(best.x)))
    _,lam=min(candidates,key=lambda t:t[0])
    return np.array([np.sqrt(lam)]),lam,objective(lam)

def configuration(cohort,d):
    models={'age_only':'age + case','age_sex':'age + C(sex) + case'}
    if cohort=='HVS':models['age_sex_region']='age + C(sex) + C(region) + case'
    if cohort=='Hodge':models['age_sex_hemisphere']='age + C(sex) + C(hemisphere) + case'
    if cohort=='GSE190452':models['age_sex_wave_proxy']='age + C(sex) + C(accession_wave_proxy) + case'
    return models

def families(cohort,d):
    out=[('major_class','cell_type',CTS,d)]
    inh=d[d.cell_type.eq('Inhibitory_Neurons')]
    if cohort=='HVS':
        neurons=d[d.cell_type.isin(['Excitatory_Neurons','Inhibitory_Neurons'])]
        fine=d[d.cell_type.isin(['Excitatory_Neurons','Inhibitory_Neurons','Oligodendrocytes'])]
        out.extend([('neuronal_subclass','subclass',sorted(neurons.subclass.unique()),neurons),
                    ('neuronal_oligo_fine','fine_type',sorted(fine.fine_type.unique()),fine)])
    if cohort=='Hodge':
        neurons=d[d.cell_type.isin(['Excitatory_Neurons','Inhibitory_Neurons'])]
        out.extend([('inhibitory_marker_subclass','subclass',sorted(inh.subclass.unique()),inh),
                    ('neuronal_fine','fine_type',sorted(neurons.fine_type.unique()),neurons)])
    if cohort=='GSE190452':
        out.extend([('inhibitory_primary','primary_test_class',['PVALB','SST','VIP','LAMP5'],inh),
                    ('inhibitory_expanded_sensitivity','reference_expanded_test_class',['PVALB','SST','VIP','LAMP5'],inh),
                    ('inhibitory_fine','fine_type',sorted(inh.fine_type.unique()),inh)])
    if cohort=='HBCC':
        out.extend([('inhibitory_subclass','subclass',sorted(inh.subclass.unique()),inh),
                    ('inhibitory_fine','fine_type',sorted(inh.fine_type.unique()),inh)])
    return out

def fit_group(d,rhs,reml=True):
    d=d.copy()
    r={'n_cells':len(d),'n_case_cells':int(d.case.sum()),'n_control_cells':int(d.case.eq(0).sum()),
       'n_case_donors':d.loc[d.case.eq(1),'donor'].nunique(),'n_control_donors':d.loc[d.case.eq(0),'donor'].nunique(),
       'effect':np.nan,'se':np.nan,'p':np.nan,'ci_low':np.nan,'ci_high':np.nan,'converged':False,
       'estimator':'REML' if reml else 'ML','formula':'age_accel ~ '+rhs,'group':'donor','random_formula':'1',
       'inference':'two-sided normal Wald z','status':'not_started','fit_version':4}
    if len(d)==0 or d.case.nunique()!=2:return dict(r,status='not_estimable_one_group_absent')
    # One common linear age calibration, never a separate line for each disease group.
    agefit=smf.ols('clock_age ~ age',d).fit();d['age_accel']=agefit.resid
    r.update(calibration_intercept=agefit.params['Intercept'],calibration_age_slope=agefit.params['age'])
    try:
        model=smf.mixedlm('age_accel ~ '+rhs,d,groups=d['donor'],re_formula='1',missing='raise')
        r['fixed_effect_rank']=int(np.linalg.matrix_rank(model.exog));r['fixed_effect_columns']=model.exog.shape[1]
        r['donor_residual_df']=int(d.donor.nunique()-r['fixed_effect_rank'])
        if r['fixed_effect_rank']!=r['fixed_effect_columns']:return dict(r,status='not_estimable_rank_deficient')
        if len(d)<=model.exog.shape[1]:return dict(r,status='not_estimable_no_residual_df')
        if r['donor_residual_df']<=0:
            return dict(r,status='not_estimable_donor_variance_unidentified',warnings='Donor-level fixed effects saturate donor means; random-intercept REML variance is unidentified.')
        start,profile_lambda,profile_objective=profile_start(model,reml)
        r['profile_initial_variance_ratio']=profile_lambda
        if profile_lambda==0:
            # Exact boundary of the same Gaussian random-intercept model: V = sigma^2 I.
            # statsmodels can invert zero random covariance incorrectly; evaluate the limiting model directly.
            x=model.exog;y=model.endog;b=np.linalg.lstsq(x,y,rcond=None)[0]
            df=len(y)-x.shape[1] if reml else len(y)
            scale=float(np.sum((y-x@b)**2)/df);cov=scale*np.linalg.inv(x.T@x)
            k=model.exog_names.index('case');se=float(np.sqrt(cov[k,k]));effect=float(b[k])
            r.update(effect=effect,se=se,p=float(2*norm.sf(abs(effect/se))),ci_low=effect-norm.ppf(.975)*se,
                ci_high=effect+norm.ppf(.975)*se,converged=True,donor_variance=0.,residual_variance=scale,ICC=0.,
                log_likelihood=float(-profile_objective-df/2*(1+np.log(2*np.pi))),
                status='estimated',optimizer='exact_zero_variance_boundary',warnings='The fitted donor variance is on the zero boundary; Wald inference uses the Gaussian model limit.',
                raw_vs_residual_disease_beta_error=float(abs(np.linalg.lstsq(x,d.clock_age.to_numpy(),rcond=None)[0][k]-effect)))
            dmean=d.groupby('donor',sort=False).first().copy();dmean['clock_age']=d.groupby('donor',sort=False).clock_age.mean()
            comp=smf.ols('clock_age ~ '+rhs,dmean).fit()
            r.update(donor_OLS_effect=float(comp.params['case']),donor_OLS_p=float(comp.pvalues['case']),
                donor_OLS_ci_low=float(comp.conf_int().loc['case',0]),donor_OLS_ci_high=float(comp.conf_int().loc['case',1]))
            return r
        default_error='';fit=None
        with warnings.catch_warnings(record=True) as ws:
            warnings.simplefilter('always')
            try:fit=model.fit(start_params=start,reml=reml,method='bfgs',full_output=True)
            except Exception as e:default_error=repr(e)
        initial_warnings=' | '.join(dict.fromkeys(str(w.message) for w in ws))
        needs_recovery=fit is None or not fit.converged or not np.isfinite(fit.llf) or not np.isfinite(fit.pvalues['case']) or 'not positive definite' in initial_warnings
        r['optimizer']='profile_initialized_bfgs';r['initial_warnings']=initial_warnings;r['initial_error']=default_error
        if needs_recovery:
            # Same likelihood and model, numerical recovery only; never select a fit by its P value.
            with warnings.catch_warnings(record=True) as ws2:
                warnings.simplefilter('always')
                recovered=model.fit(start_params=start,reml=reml,method='powell',full_output=True)
            recovery_warnings=' | '.join(dict.fromkeys(str(w.message) for w in ws2))
            r['initial_llf']=float(fit.llf) if fit is not None else np.nan
            r['powell_llf']=float(recovered.llf)
            if recovered.converged and np.isfinite(recovered.llf) and (fit is None or not fit.converged or not np.isfinite(fit.llf) or not np.isfinite(fit.pvalues['case']) or recovered.llf>=fit.llf-1e-6):
                fit=recovered;r['optimizer']='powell_recovery';r['warnings']=recovery_warnings
            else:r['warnings']=initial_warnings+' | recovery: '+recovery_warnings
        else:r['warnings']=initial_warnings
        if fit is None:raise RuntimeError(default_error)
        lo,hi=fit.conf_int().loc['case'];variance=float(fit.cov_re.iloc[0,0])
        r.update(effect=float(fit.fe_params['case']),se=float(fit.bse_fe['case']),p=float(fit.pvalues['case']),
                 ci_low=float(lo),ci_high=float(hi),converged=bool(fit.converged),donor_variance=variance,
                 residual_variance=float(fit.scale),ICC=variance/(variance+fit.scale),log_likelihood=float(fit.llf),
                 status='estimated' if fit.converged and np.isfinite(fit.pvalues['case']) else 'fit_not_reliable')
        # Algebra audit: GLS refit of raw age using this fitted covariance must preserve the disease coefficient.
        x=model.exog;y=d.clock_age.to_numpy();xty=np.zeros(x.shape[1]);xtx=np.zeros((x.shape[1],x.shape[1]))
        for inds in model.row_indices.values():
            xi=x[inds];yi=y[inds];n=len(inds);a=variance/(fit.scale+n*variance)
            vxi=(xi-a*xi.sum(axis=0))/fit.scale;vyi=(yi-a*yi.sum())/fit.scale
            xtx+=xi.T@vxi;xty+=xi.T@vyi
        beta=np.linalg.solve(xtx,xty);diff=float(abs(beta[model.exog_names.index('case')]-r['effect']))
        r['raw_vs_residual_disease_beta_error']=diff
        if not np.isclose(diff,0,atol=1e-6,rtol=0):raise AssertionError(('residual algebra',diff))
        # A donor-mean OLS comparator explains the implementation change; it is not the new primary test.
        dmean=d.groupby('donor',sort=False).first().copy();dmean['clock_age']=d.groupby('donor',sort=False).clock_age.mean()
        comp=smf.ols('clock_age ~ '+rhs,dmean).fit()
        r.update(donor_OLS_effect=float(comp.params['case']),donor_OLS_p=float(comp.pvalues['case']),
                 donor_OLS_ci_low=float(comp.conf_int().loc['case',0]),donor_OLS_ci_high=float(comp.conf_int().loc['case',1]))
    except Exception as e:
        r.update(status='fit_error',error=repr(e))
    return r

def main(cohort):
    d=pd.read_csv(T/f'{cohort}_cells.csv.gz',dtype={'fine_type':str})
    mods=configuration(cohort,d)
    refs={'standard':d} if cohort!='HBCC' else {s:d[d.case.eq(1)|d.disease.eq(s)] for s in ['normal','schizophrenia']}
    # Build and freeze all families and the model schedule before the first hypothesis test.
    specs=[]
    for ref,dd in refs.items():
        for fam,col,labels,data in families(cohort,dd):
            for name,rhs in mods.items():
                specs.append(dict(cohort=cohort,reference=ref,family=fam,group_column=col,labels=labels,
                                  model=name,rhs=rhs,estimator='REML'))
            # The article does not specify ML vs REML; expose ML sensitivity for broad classes and VIP-relevant classes.
            if fam=='major_class' or 'subclass' in fam or fam.startswith('inhibitory_primary'):
                for name,rhs in mods.items():
                    specs.append(dict(cohort=cohort,reference=ref,family=fam,group_column=col,labels=labels,
                                      model=name,rhs=rhs,estimator='ML'))
    spath=O/f'analysis_plan_{cohort}.json'
    plan={'created_before_fits':True,'statsmodels':statsmodels.__version__,'new_cell_gene_filters':False,
          'source_input_sha256':hashlib.sha256((T/f'{cohort}_cells.csv.gz').read_bytes()).hexdigest(),
          'calibration':'cell-weighted OLS on pooled cases and controls, shared slope/intercept within each tested group',
          'primary_estimation':'REML default; ML sensitivity is separate','specs':specs}
    if spath.exists():assert json.loads(spath.read_text())==plan
    else:spath.write_text(json.dumps(plan,indent=2))
    cache=T/f'{cohort}_fits.jsonl';done={};rows=[]
    if cache.exists():
        for line in cache.read_text().splitlines():
            v=json.loads(line);done[(v['reference'],v['family'],v['model'],v['estimator'],v['label'])]=v
    for s in specs:
        data=refs[s['reference']]
        # Limit this family to the same parent classes used to define its labels.
        data=next(v[3] for v in families(cohort,data) if v[0]==s['family'])
        for label in s['labels']:
            key=(s['reference'],s['family'],s['model'],s['estimator'],str(label))
            if key in done:
                old=done[key]
                retry=old['status'] in ['fit_error','fit_not_reliable'] or 'not positive definite' in old.get('warnings','')
                finished=old.get('fit_version')==4 and (not retry or old.get('optimizer')=='powell_recovery')
                if finished:rows.append(old);continue
            g=data[data[s['group_column']].astype(str).eq(str(label))]
            start=time.time();r=fit_group(g,s['rhs'],s['estimator']=='REML')
            r.update({k:s[k] for k in ['cohort','reference','family','model','estimator']})
            r.update(label=str(label),family_size=len(s['labels']),seconds=time.time()-start)
            with cache.open('a') as f:f.write(json.dumps(r)+'\n')
            rows.append(r);print(cohort,s['family'],s['model'],s['estimator'],label,r['status'],r.get('effect'),r['p'],round(r['seconds'],2),flush=True)
    res=pd.DataFrame(rows)
    for _,ix in res.groupby(['reference','family','model','estimator']).groups.items():
        # Invalid fits remain in the declared family, with missing results explicitly retained.
        ok=res.loc[ix,'status'].eq('estimated') & res.loc[ix,'p'].notna()
        ps=res.loc[ix,'p'].where(ok,1)
        res.loc[ix,'q_BH']=pd.Series(multipletests(ps,method='fdr_bh')[1],index=ix).where(ok)
        p=res.loc[ix,'donor_OLS_p'];res.loc[ix,'donor_OLS_q_BH']=pd.Series(multipletests(p.fillna(1),method='fdr_bh')[1],index=ix).where(p.notna())
    res.to_csv(T/f'{cohort}_mixedlm_results.csv',index=False)
    print('COMPLETED',cohort,len(res),'fits',flush=True)

if __name__=='__main__':
    for cohort in sys.argv[1:]:main(cohort)
