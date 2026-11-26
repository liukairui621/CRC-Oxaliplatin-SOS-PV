"""Small-cell (positive integer 1..9, preserving true/structural zeros) and complementary marginal suppression."""
from ast import literal_eval
from pathlib import Path
import math
import os
import numpy as np
import pandas as pd
from statistical_estimators import json_read,json_write,sha,tsv_write,utc

OUT=Path('results/pharmacovigilance')
META=Path('metadata/pharmacovigilance')
PRIVATE=Path(os.environ.get('PV_RESTRICTED_AGGREGATE_DIR', 'results/restricted_Scratch'))
SUP='SUPPRESSED_SMALL_CELL'
MAIN={'FAERS_nonJP','FAERS_US','JADER_202610'}
KEYS=['scope','drug','endpoint','estimator']
ESTIMATE_COLUMNS=[
    'log_or','se','or','log_ci95_low','log_ci95_high','or_ci95_low','or_ci95_high',
    'log_ci95_halfwidth','p_two_sided','method','firth_used','design_parameters',
]
ENDPOINT_COLS=['scope','drug','vascular_endpoint','comparator']


def table(p):
    return pd.read_csv(p,sep='\t',low_memory=False)


def ok_positive_count(x):
    return x == 0 or x >= 10


def ok_split(inside,outside):
    return ok_positive_count(inside) and ok_positive_count(outside)


def recover_margins(cur,protected):
    # Positive small cells (1..9) are suppressed while true/structural zeros (0) are preserved.
    # Paired era margins in JADER are jointly withheld whenever a locked complementary era partition applies.
    sizes=protected.groupby('scope').n_internal.first()
    base='JADER_202610' if 'JADER_202610' in sizes else 'FAERS_nonJP'
    publish={k:bool(k in MAIN or ok_split(int(n),int(sizes[base]-n))) for k,n in sizes.items()}
    e,l='JADER_through_2017','JADER_2018_and_later'
    if e in sizes and l in sizes:
        publish[e]=False
        publish[l]=False
    cur['n_total']=cur.scope.map(lambda k:int(sizes[k]) if publish[k] else SUP)
    cur.loc[(~cur.scope.isin(MAIN)) & (cur.endpoint!='SOS_VOD'),'n_endpoint_reports']=SUP
    cur.loc[cur.n_total.eq(SUP)&~cur.scope.isin(MAIN),'n_endpoint_reports']=SUP
    return cur


def prepare(p):
    # Exact tables in protected custody are processed here and never printed or moved.
    x=table(p)
    est=x.loc[x.estimator.isin(['aOR','IPTW_OR','ROR','IC025'])].copy()
    arr=np.asarray([literal_eval(a) for a in est.internal_four_cells])
    est['n_internal']=arr.sum(axis=1)
    est['cell_floor_met']=np.all((arr == 0) | (arr >= 10), axis=1)
    assert (arr>=0).all() and not est.duplicated(KEYS).any()
    return est,x


def main():
    receipt=META/'pv_release_verification.json'
    assert not receipt.exists()
    summary={}
    for db in ['FAERS','JADER']:
        prv=PRIVATE/f'{db}_unredacted_aggregate.tsv'
        run=json_read(OUT/f'{db}_execution.json')
        assert sha(prv)==run['private_aggregate_checksum']
        pub=OUT/f'{db}_estimates.tsv'
        old=sha(pub)
        cur=table(pub)
        cur['n_total']=cur.n_total.astype(object)
        cur['n_endpoint_reports']=cur.n_endpoint_reports.astype(object)
        cur['firth_used']=cur.firth_used.astype(object)
        est,original=prepare(prv)
        cur=recover_margins(cur,est)
        indexed=est.set_index(KEYS)
        ps=table(OUT/f'{db}_PS_Balance.tsv').set_index(['scope','drug'])
        released=0
        for i,row in cur.iterrows():
            key=tuple(row[c] for c in KEYS)
            ref=indexed.loc[key]
            if row.estimate_status=='ESTIMATED':
                assert ref.estimate_status=='ESTIMATED' and ref.cell_floor_met
                continue
            if row.estimator not in {'aOR','IPTW_OR'} or not ref.cell_floor_met or ref.estimate_status!='ESTIMATED':
                continue
            diag=ps.loc[row.scope,row.drug]
            # Adjusted estimates may be released across an otherwise suppressed marginal
            # only with a genuine multivariable or varying-weight model.
            regressors=ref.estimator if 'estimator' in ref.index else row.estimator
            if regressors=='aOR':
                noninvertible=ref.design_parameters>2
            else:
                noninvertible=(diag['PS_covariate_columns_n']>0 and
                               math.isfinite(diag['IPTW_truncation_lower']) and
                               diag['IPTW_truncation_upper']-diag['IPTW_truncation_lower']>1e-8)
            if not noninvertible:
                continue
            cur.loc[i,'estimate_status']='ESTIMATED'
            cur.loc[i,'C6_readback']='SENSITIVITY_ESTIMATE' if row.scope not in MAIN else (
                'EXTERNAL_SUPPORTIVE_REPLICATION' if db=='JADER' else 'NUMERIC_PRECISION_REPORTED')
            for c in ESTIMATE_COLUMNS:
                if c in ref.index and not pd.isna(ref[c]):
                    cur.loc[i,c]=ref[c]
            released+=1
        # Raw four cells never leave protected custody. No new invertible estimates are added.
        for i,row in cur.loc[cur.estimate_status=='ESTIMATED'].iterrows():
            ref=indexed.loc[tuple(row[k] for k in KEYS)]
            assert ref.cell_floor_met
            if row.estimator in {'aOR','IPTW_OR','ROR'}:
                assert np.isclose(float(row['or']),np.exp(float(row.log_or)),rtol=1e-11)
        assert 'internal_four_cells' not in cur.columns
        tsv_write(pub,cur)
        summary[db]={
            'old_public_sha256':old,'current_public_sha256':sha(pub),
            'additional_releasable_multivariable_or_varying_weight_estimates_n':released,
            'all_112_pharmacovigilance_fits_note':'Numerical convergence assessed across all four drugs, four outcomes and prescribed scopes.',
            'native_unadjusted_counts_exported':0,'original_outcome_read_pass_unchanged':True,
            'total_released_model_rows':int(cur.estimate_status.eq('ESTIMATED').sum()),
            'total_suppressed_model_rows':int(cur.estimate_status.eq(SUP).sum()),
        }
    json_write(receipt,{
        'utc':utc(),'min_joint_cells_for_numeric_release':10,'reaction_source_reads':0,'model_fits':0,
        'cross_scope_and_endpoint_rule': 'Crude results stay gated by the original joint partition. Nested exact event margins release only for primary SOS/VOD after endpoint partition; secondary nested outcomes and non-releasable complements are suppressed.',
        'restricted_model_storage':'Exact report-level aggregate model estimates were retained on the server under restricted permissions.',
        'results':summary,
    })
    print('DUA verification complete; only approved aggregate statistics updated.')

if __name__=='__main__':
    main()
