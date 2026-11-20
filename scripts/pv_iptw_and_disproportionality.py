"""Multi-estimator propensity-weighted pharmacovigilance modeling and paired negative-control specificity analyses in FAERS and JADER."""
from collections import Counter,defaultdict
from pathlib import Path
import argparse
import os
import subprocess

import numpy as np
import pandas as pd
from scipy import special, stats
from sklearn.linear_model import LogisticRegression

from statistical_estimators import (MISSING,categorical_design,effect,has_binary_separation,independent_design,
                            json_read,json_write,logit,sha,tsv_write,utc)
from pv_cohort_builder import (BASE_CATS,DRUGS,ENDPOINTS,MEDS,JADER_PATH,
                               faers_exposure,faers_outcome,jader_exposure,jader_outcome)

ROOT=Path.cwd()
OUT=ROOT/'results/pharmacovigilance'
META=ROOT/'metadata/pharmacovigilance'
PRIVATE=Path(os.environ.get('PV_RESTRICTED_AGGREGATE_DIR', 'results/restricted_Scratch'))
MIN_CELL=10
SUPPRESS='SUPPRESSED_SMALL_CELL'
ALL='all_eligible'
DISTINCT='specific_SOS_or_vascular_PT_union'
DILI='generic_DILI_separate'
PARSE_TAG='RERUN_FOR_PUBLICATION_ONLY'


def plan():
    return {
        'gate':'Gate4',
        'endpoint_scope':list(ENDPOINTS),
        'exposures':list(DRUGS),'other_co_medications_considered':list(MEDS),
        'age_year_edges':[0,40,60,70,80,121],
        'sex_classes':['Female','Male',MISSING],
        'calendar_era':['Through2017','2018_2021','2022_2026',MISSING],
        'year_source_FAERS':'FDA_DT on latest report',
        'year_source_JADER':'report year/quarter on latest report',
        'age_source_JADER':'exact ages, repeated decades represented by band midpoints, bounded intervals only if unambiguous',
        'missing_covariate_policy':'Separate unknown category in main and predeclared complete age-sex sensitivity',
        'PS':'Within cohort and scope, exposure-only L2 logistic C=1; independent nuisance columns; no reaction variables',
        'IPTW':'Stabilized ATE weights; winsorize at pooled 1st and 99th percentiles bounded to [0.1,10]',
        'ASMD':'Max over nonconstant exposure-model dummy columns, scaled by preweight within-arm pooled variance',
        'satisfactory_postweight_ASMD_strict_upper_bound':.10,
        'two_sided_significance_threshold':.05,
        'max_ci_log_or_halfwidth':.40,
        'Firth_trigger':'Any sparse exposure-by-endpoint cell under 10, binary nuisance separation, or failed ML convergence',
        'Firth_intervals':'95% Wald intervals using fitted Fisher information; explicit method in output',
        'IPTW_variance':'Case-report score sandwich treating fitted/truncated weights as fixed; HC1 finite-sample scale.',
        'DILI_specificity':'Within-report log IPTW-OR difference versus generic DILI. Paired influence-function covariance, same co-medication-specific weights.',
        'IC025':'Fixed Gamma(.5,.5 shape/rate) shrinkage on observed/expected Poisson rate, log2 posterior 0.025 quantile.',
        'ROR':'Same selected-case denominator, Haldane-Anscombe +0.5 on all cells only if crude table has zero.',
        'JADER_design':'Single frozen outcome evaluation per planned estimator from local PS. External supportive replication.',
        'DUA':{'minimum_independent_reports_per_joint_cell':MIN_CELL,
               'exact_report_cells_exported':False,
               'cross_release':'Each crude result and endpoint marginal tested against an accumulated partition of safe releases. Small and inferable complementary amounts suppressed.',
               'adjusted_models':'Suppress exact estimates from numerically sparse cells and any adjusted/unweighted-equivalent model reconstructing a protected crude count.'},
        'sensitivity_scopes':{'FAERS':['FAERS_US','FAERS_nonJP_complete_age_sex'],
                              'JADER':['JADER_complete_age_sex','JADER_through_2017','JADER_2018_and_later']},
    }


def scopes(name,data):
    full=np.ones(len(data),dtype=bool)
    cc=(data.age_group!=MISSING)&(data.sex_group!=MISSING)
    if name=='FAERS':
        return {'FAERS_nonJP':full,'FAERS_US':data.US.to_numpy(), 'FAERS_nonJP_complete_age_sex':cc.to_numpy()}
    return {'JADER_202610':full,'JADER_complete_age_sex':cc.to_numpy(),
            'JADER_through_2017':data.report_era.eq('Through2017').to_numpy(),
            'JADER_2018_and_later':data.report_era.isin(['2018_2021','2022_2026']).to_numpy()}


def effective_n(w):
    return float(w.sum()**2/(w@w))


def asmd(x,arm,weights,denom):
    mu=[]
    for group in (False,True):
        yes=arm==group
        mu.append(np.average(x[yes,:],axis=0,weights=weights[yes]))
    with np.errstate(divide='ignore',invalid='ignore'):
        result=np.divide(abs(mu[1]-mu[0]),denom,out=np.zeros(denom.size),where=denom>0)
    constant=(denom==0)&(abs(mu[1]-mu[0])>1e-12)
    if np.any(constant):
        return None
    return float(result.max()) if len(result) else 0.


def fit_exposure(data,name,drug):
    arm=data[drug].to_numpy(dtype=bool)
    identity={'scope':name,'drug':drug,'stat_unit':'deduplicated_case_report'}
    # Do not produce potentially identifying overlap or balance diagnostics for an exposure arm <10.
    if min(arm.sum(),len(arm)-arm.sum())<MIN_CELL:
        return None,identity|{'ps_status':SUPPRESS}
    covariates=categorical_design(data,BASE_CATS,[other for other in MEDS if other!=drug])
    d,kept,_=independent_design(arm,covariates)
    assert d is not None
    xx=covariates.loc[:,kept].to_numpy(float)
    a0=arm.mean()
    if xx.shape[1]:
        ps=LogisticRegression(C=1.,solver='lbfgs',max_iter=1500,tol=1e-9).fit(xx,arm).predict_proba(xx)[:,1]
    else:
        ps=np.full(len(arm),a0)
    assert np.all((ps>0)&(ps<1)) and np.isfinite(ps).all()
    raw=np.where(arm,a0/ps,(1-a0)/(1-ps))
    bounds=np.clip(np.quantile(raw,[.01,.99]),.1,10.)
    w=np.clip(raw,*bounds)
    denom=np.sqrt(.5*(xx[arm,:].var(axis=0,ddof=1)+xx[~arm,:].var(axis=0,ddof=1)))
    pre=asmd(xx,arm,np.ones(len(arm)),denom)
    post=asmd(xx,arm,w,denom)
    overlap_lo=float(max(ps[arm].min(),ps[~arm].min()))
    overlap_hi=float(min(ps[arm].max(),ps[~arm].max()))
    available=(ps>=overlap_lo)&(ps<=overlap_hi)
    diagnostics=identity|{
        'ps_status':'FITTED_EXPOSURE_ONLY','preweight_max_ASMD':pre,'postweight_max_ASMD':post,
        'balance_below_point10':post is not None and post<.10,
        'common_support_lower':overlap_lo,'common_support_upper':overlap_hi,
        'common_support_share':float(available.mean()),
        'IPTW_truncation_lower':float(bounds[0]),'IPTW_truncation_upper':float(bounds[1]),
        'ESS_Kish':effective_n(w),'ESS_exposed':effective_n(w[arm]),'ESS_unexposed':effective_n(w[~arm]),
        'PS_covariate_columns_n':len(kept),
    }
    return (arm,d,w,diagnostics),diagnostics


def contingency(x,y):
    return np.array([np.sum(x&y),np.sum(x&~y),np.sum(~x&y),np.sum(~x&~y)],dtype=int)


def crude(c):
    corrected=bool(np.min(c)==0)
    a,b,d,e=c.astype(float)+(.5 if corrected else 0.)
    return effect(np.log(a)+np.log(e)-np.log(b)-np.log(d),np.sqrt(sum(1/(c+(.5 if corrected else 0.)))))|{
        'method':'crude ROR with Haldane–Anscombe only if zero','zero_cell_correction_used':corrected,
    }


def ic(c):
    a,b,d,e=map(float,c)
    expected=(a+b)*(a+d)/sum(c)
    interval=stats.gamma.ppf([.025,.975],a+.5,scale=1/(expected+.5))
    return {'estimate_status':'ESTIMATED','method':'fixed Gamma-Poisson information component',
            'ic':float(np.log2((a+.5)/(expected+.5))),
            'ic025':float(np.log2(interval[0])),'ic975':float(np.log2(interval[1]))}


def weighted(x,y,w):
    infl=np.zeros(len(y))
    log_odds=[]
    for arm in (False,True):
        p= x==arm
        mu=float(np.dot(w[p],y[p])/w[p].sum())
        if not 0<mu<1:
            return {'estimate_status':'NOT_ESTIMABLE_ZERO_WEIGHTED_ARM_EVENT','method':'IPTW sandwich'},None
        s=1 if arm else -1
        log_odds.append(float(special.logit(mu)))
        infl[p]=s*w[p]*(y[p]-mu)/(w[p].sum()*mu*(1-mu))
    hc1=np.sqrt(len(w)/(len(w)-2))
    infl*=hc1
    ans=effect(log_odds[1]-log_odds[0],np.linalg.norm(infl))
    return ans|{'method':'stable IPTW report-level sandwich (HC1; weights fixed)'},infl


class ReleasePartition:
    """An exact output may refine the public partition only above the disclosure floor."""
    def __init__(self,n):
        self.labels=np.zeros(n,dtype=np.int64)

    def accept(self,*masks):
        lab=self.labels
        for mask in masks:
            lab=2*lab+mask.astype(np.int64)
            _,lab=np.unique(lab,return_inverse=True)
        sizes=np.bincount(lab)
        if len(sizes)==0 or np.min(sizes)<MIN_CELL:
            return False
        self.labels=lab
        return True


def release_denominators(subsets,y,data):
    bases={'FAERS_nonJP','FAERS_US','JADER_202610'}
    alln={}
    events_public={}
    for ep in ENDPOINTS:
        part=ReleasePartition(len(data))
        # Already released main margins are kept. Remaining margins must not split an existing atom below the floor.
        for scope,mask in subsets.items():
            event=y[ep].to_numpy(bool)
            if scope in bases:
                release=part.accept(mask,mask&event)
                assert release
            else:
                release=part.accept(mask,mask&event)
            events_public[(scope,ep)]=int(np.sum(mask&event)) if release else SUPPRESS
            alln.setdefault(scope, bool(release))
            alln[scope] = bool(alln[scope] and release)
    return {key:int(mask.sum()) if alln[key] else SUPPRESS for key,mask in subsets.items()},events_public


def analyze(name,data,y,subsets,ps):
    pub=[]
    private=[]
    public_spec=[]
    raw_release={drug:ReleasePartition(len(data)) for drug in DRUGS}
    n_mask,event_mask=release_denominators(subsets,y,data)
    for scope,keep in subsets.items():
        xx=data.loc[keep]
        for drug in DRUGS:
            prep=ps[scope,drug]
            arm_full=data[drug].to_numpy(bool)
            inf={}
            epstatus={}
            for endpoint in ENDPOINTS:
                yall=y[endpoint].to_numpy(bool)
                target=yall[keep]
                arm=arm_full[keep]
                c=contingency(arm,target)
                fully_observed=c.min()>=MIN_CELL
                eligible_marginal=n_mask[scope]!=SUPPRESS and event_mask[(scope,endpoint)]!=SUPPRESS
                disclosure=bool(fully_observed and eligible_marginal and raw_release[drug].accept(keep,keep&arm_full,keep&yall,keep&arm_full&yall))
                fields={
                    'database':name,'scope':scope,'drug':drug,'endpoint':endpoint,'stat_unit':'deduplicated_case_report',
                    'n_total':n_mask[scope],'n_endpoint_reports':event_mask[(scope,endpoint)],
                    'joint_support_status':'ALL_JOINT_CELLS_AT_LEAST_10' if fully_observed else SUPPRESS,
                    'release_checked_against_prior_nested_outputs':True,
                    'estimated_after_ps_completed':True,
                }
                rows={}
                if prep is not None and np.unique(target).size==2:
                    ps_arm,d,w,diag=prep
                    assert np.array_equal(ps_arm,arm)
                    rows['aOR']=logit(d,target,sparse=not fully_observed or has_binary_separation(d,target))
                    rows['IPTW_OR'],inf[endpoint]=weighted(arm,target,w)
                    rows['ROR']=crude(c)
                    rows['IC025']=ic(c)
                    varying_weights=(np.unique(w[arm]).size>1 or np.unique(w[~arm]).size>1)
                else:
                    for method in ['aOR','IPTW_OR','ROR','IC025']:
                        rows[method]={'estimate_status':'NOT_ESTIMABLE_EXPOSURE_OR_ENDPOINT','method':'NA'}
                    varying_weights=False
                    inf[endpoint]=None
                for method,est in rows.items():
                    private.append(fields|{'estimator':method,'internal_four_cells':[int(v) for v in c]}|est)
                    if method in {'ROR','IC025'}:
                        allowed=disclosure
                    elif method=='aOR':
                        allowed=fully_observed and eligible_marginal and (disclosure or est.get('design_parameters',0)>2)
                    else:
                        allowed=fully_observed and eligible_marginal and (disclosure or varying_weights)
                    if not allowed:
                        est={'estimate_status':SUPPRESS,'method':'suppressed aggregate model where joint or complementary cells need protection'}
                    width=est.get('log_ci95_halfwidth')
                    c6='NOT_ASSESSED_OR_SUPPRESSED'
                    if width is not None:
                        if scope=='JADER_202610':
                            c6='EXTERNAL_SUPPORTIVE_REPLICATION'
                        elif scope!='FAERS_nonJP':
                            c6='SENSITIVITY_ESTIMATE'
                        elif width>.40:
                            c6='LOG_OR_CI_TOO_WIDE'
                        elif method=='IPTW_OR' and not prep[3]['balance_below_point10']:
                            c6='BALANCE_LIMIT_EXCEEDED'
                        else:
                            c6='NUMERIC_PRECISION_AND_MIN_EVENT_CHECKS_MET'
                    pub.append(fields|{'estimator':method,'C6_readback':c6}|est)
                epstatus[endpoint]=fully_observed and eligible_marginal
            # Paired end-point contrast uses the very same reports and weights.
            for ep in ENDPOINTS[:-1]:
                base={'database':name,'scope':scope,'drug':drug,'vascular_endpoint':ep,'comparator':DILI,
                      'stat_unit':'deduplicated_case_report','estimand':'log IPTW OR for vascular outcome minus log IPTW OR for generic DILI'}
                a,b=inf.get(ep),inf.get(DILI)
                if a is not None and b is not None:
                    wp=prep[2]
                    original=y.loc[keep]
                    aa=weighted(arm,original[ep].to_numpy(bool),wp)[0]
                    bb=weighted(arm,original[DILI].to_numpy(bool),wp)[0]
                    diff=effect(aa['log_or']-bb['log_or'],np.linalg.norm(a-b))
                    diff['variance_design']='paired covariance across end-point influence scores on identical reports'
                else:
                    diff={'estimate_status':'NOT_ESTIMABLE_ONE_ENDPOINT'}
                private.append(base|{'estimator':'IPTW_paired_endpoint_difference'}|diff)
                if not (epstatus[ep] and epstatus[DILI]):
                    diff={'estimate_status':SUPPRESS}
                public_spec.append(base|diff)
    return pub,private,public_spec


def audit(label):
    return {'stage': label, 'utc': utc()}


def run_database(name,scout,lock_hash):
    if name=='FAERS':
        data,link,fingerprints=faers_exposure(scout)
    else:
        source=scout['inputs']['JADER'][0]
        assert sha(JADER_PATH)==source['sha256']
        data,link,fingerprints=jader_exposure()
        fingerprints['sha256']=source['sha256']
    sub=scopes(name,data)
    prep={}
    ps_rows=[]
    for scope,mask in sub.items():
        for drug in DRUGS:
            prep[scope,drug],diag=fit_exposure(data.loc[mask],scope,drug)
            ps_rows.append(diag)
    fs=META/f'{name}_PS_before_outcomes.json'
    json_write(fs,{'database':name,'utc':utc(),'protocol_sha256':lock_hash,
                   'n_full_exposure_cohort':len(data),'exposure_models_fitted_n':sum(x is not None for x in prep.values()),
                   'reaction_file_open_count_at_seal':0,'archive_fingerprints':fingerprints,
                   'ps_input_fields':list(BASE_CATS+MEDS),'outcome_fields_supplied_to_ps':[],
                   'case_row_files_written':0,'report_ids_exported':0,
                   'covariate_missing_rate_in_full':{
                      k:float(np.mean(data[k]==MISSING)) if min(int((data[k]==MISSING).sum()),int((data[k]!=MISSING).sum()))>=MIN_CELL
                      else SUPPRESS for k in BASE_CATS}})
    ps_sha=sha(fs)
    # Boundary: all PS models and diagnostics have been fitted in memory before opening reactions.
    print(name,'pre-outcome weighting complete',flush=True)
    if name=='FAERS':
        y,matched=faers_outcome(data,link)
    else:
        y,matched=jader_outcome(data,link)
    assert sha(fs)==ps_sha
    extra=len(data)-matched
    table,priv,spec=analyze(name,data,y,sub,prep)
    # Restricted aggregate analytical custody; this path is outside the project and sync allowlist.
    private=PRIVATE/f'{name}_unredacted_aggregate.tsv'
    assert not private.exists()
    tsv_write(private,priv)
    os.chmod(private,0o600)
    tsv_write(OUT/f'{name}_estimates.tsv',table)
    tsv_write(OUT/f'{name}_PS_Balance.tsv',ps_rows)
    tsv_write(OUT/f'{name}_vascular_specificity.tsv',spec)
    json_write(OUT/f'{name}_execution.json',{
        'utc':utc(),'database':name,'policy_sha256':lock_hash,'before_outcome_receipt':str(fs.relative_to(ROOT)),
        'before_outcome_sha256':ps_sha,'exact_reaction_table_reads':1 if name=='JADER' else len(link),
        'outcome_association_passes':1,'n_full':len(data),'missing_reaction_matches':extra if extra>=MIN_CELL else SUPPRESS,
        'effect_rows':len(table),'specificity_rows':len(spec),'patient_rows_exported':0,'native_joint_cell_counts_exported':0,
        'unsuppressed_model_rows':sum(x['estimate_status']=='ESTIMATED' for x in table),
        'private_aggregate_checksum':sha(private),
        'privacy_floor':MIN_CELL,
    })
    audit('Gate4A' if name=='FAERS' else 'Gate4B')
    print(name,'aggregate models and design audit complete',flush=True)


def main():
    args=argparse.ArgumentParser()
    args.add_argument('--only',choices=['FAERS','JADER'])
    opt=args.parse_args()
    assert (ROOT/'results/tumor_response_gse104645/gate3_execution.json').is_file(), 'Prior transcriptomic deliverables required'
    OUT.mkdir(parents=True,exist_ok=True)
    META.mkdir(parents=True,exist_ok=True)
    PRIVATE.mkdir(mode=0o700,exist_ok=True)
    os.chmod(PRIVATE,0o700)
    lock=META/'pv_protocol_preoutcome.json'
    protocol=plan()
    if lock.exists():
        assert json_read(lock)['protocol']==protocol
    else:
        json_write(lock,{'written_utc':utc(),'protocol':protocol})
    lock_hash=sha(lock)
    scout=json_read('metadata/stage1_scout_summary.json')
    for name in ([opt.only] if opt.only else ['FAERS','JADER']):
        existing=OUT/f'{name}_execution.json'
        if existing.exists():
            assert json_read(existing)['policy_sha256']==lock_hash
            print(name,'existing completed estimates retained',flush=True)
            continue
        if (PRIVATE/f'{name}_unredacted_aggregate.tsv').exists():
            raise RuntimeError('Recover the existing restricted aggregate after interruption before reopening reactions')
        run_database(name,scout,lock_hash)

if __name__=='__main__':
    main()
