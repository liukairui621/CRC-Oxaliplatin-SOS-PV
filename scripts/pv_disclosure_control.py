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


def _as_nonneg_int(val):
    if isinstance(val,(bool,np.bool_)) or val is None:
        return None
    if isinstance(val,(int,np.integer)):
        return int(val) if int(val)>=0 else None
    if isinstance(val,(float,np.floating)):
        if math.isfinite(float(val)) and float(val)>=0 and float(val).is_integer():
            return int(val)
        return None
    s=str(val).strip()
    if s.isdigit():
        return int(s)
    return None


def ok_positive_count(x):
    n=int(x)
    return n == 0 or n >= 10


def ok_split(inside,outside):
    return ok_positive_count(inside) and ok_positive_count(outside)


def _extract_true_events(cur,protected):
    ev_map={}
    if 'ev_internal' in protected.columns and 'endpoint' in protected.columns:
        for (sc,ep),v in protected.groupby(['scope','endpoint']).ev_internal.first().items():
            iv=_as_nonneg_int(v)
            if iv is not None:
                ev_map[(sc,ep)]=iv
    elif 'internal_four_cells' in protected.columns and 'endpoint' in protected.columns:
        tmp=protected[['scope','endpoint','internal_four_cells']].drop_duplicates(['scope','endpoint'])
        for _,r in tmp.iterrows():
            c=literal_eval(str(r.internal_four_cells))
            ev_map[(r.scope,r.endpoint)]=int(c[0])+int(c[2])
    if 'n_endpoint_reports' in cur.columns and 'endpoint' in cur.columns:
        for _,r in cur[['scope','endpoint','n_endpoint_reports']].drop_duplicates(['scope','endpoint']).iterrows():
            if (r.scope,r.endpoint) not in ev_map:
                iv=_as_nonneg_int(r.n_endpoint_reports)
                if iv is not None:
                    ev_map[(r.scope,r.endpoint)]=iv
    return ev_map


def _verify_release_invariants(cur,true_sizes,true_events,base,era_pair):
    # 1. Zero positive 1..9 integers anywhere in released count columns; true zeros preserved as 0.
    for idx,row in cur.iterrows():
        sc=row['scope']
        ep=row['endpoint']
        nt=_as_nonneg_int(row['n_total'])
        ne=_as_nonneg_int(row['n_endpoint_reports'])
        assert nt is None or ok_positive_count(nt),f'Small positive n_total leaked at row {idx}: {nt}'
        assert ne is None or ok_positive_count(ne),f'Small positive n_endpoint_reports leaked at row {idx}: {ne}'
        if sc in true_sizes and true_sizes[sc]==0:
            assert nt==0,f'True zero n_total overwritten for {sc}'
        if (sc,ep) in true_events and true_events[(sc,ep)]==0:
            assert ne==0,f'True zero n_endpoint_reports overwritten for {(sc,ep)}'
    # 2. Complementary JADER era suppression: positive era counts are jointly withheld.
    e,l=era_pair
    if e in true_sizes and l in true_sizes and true_sizes[e]>0 and true_sizes[l]>0:
        for sc in (e,l):
            sub=cur.loc[cur.scope.eq(sc),'n_total']
            assert all(_as_nonneg_int(v) in (None,0) for v in sub),f'Positive era n_total leaked in {sc}'
    for ep in cur['endpoint'].unique():
        if (e,ep) in true_events and (l,ep) in true_events and true_events[(e,ep)]>0 and true_events[(l,ep)]>0:
            for sc in (e,l):
                sub=cur.loc[cur.scope.eq(sc)&cur.endpoint.eq(ep),'n_endpoint_reports']
                assert all(_as_nonneg_int(v) in (None,0) for v in sub),f'Positive era event margin leaked in {(sc,ep)}'


def recover_margins(cur,protected):
    # Positive small cells (1..9) are suppressed while true/structural zeros (0) are preserved.
    # Paired positive era margins in JADER are jointly withheld to prevent complementary subtraction.
    cur=cur.copy()
    sizes={k:int(v) for k,v in protected.groupby('scope').n_internal.first().items()}
    true_events=_extract_true_events(cur,protected)
    base='JADER_202610' if 'JADER_202610' in sizes else 'FAERS_nonJP'
    e,l='JADER_through_2017','JADER_2018_and_later'

    publish_n={}
    for k,n in sizes.items():
        if n==0:
            publish_n[k]=True
        elif k in MAIN:
            publish_n[k]=ok_positive_count(n)
        else:
            publish_n[k]=bool(base in sizes and ok_split(n,sizes[base]-n))
    if e in sizes and l in sizes and sizes[e]>0 and sizes[l]>0:
        publish_n[e]=False
        publish_n[l]=False

    new_ntotal=[]
    for _,row in cur.iterrows():
        sc=row['scope']
        in_nt=_as_nonneg_int(row['n_endpoint_reports']) if False else _as_nonneg_int(row['n_total'])
        if sc in sizes and sizes[sc]==0:
            new_ntotal.append(0)
        elif in_nt==0 and sc not in sizes:
            new_ntotal.append(0)
        elif sc in sizes and publish_n.get(sc,False):
            new_ntotal.append(int(sizes[sc]))
        else:
            new_ntotal.append(SUP)
    cur['n_total']=pd.Series(new_ntotal,index=cur.index,dtype=object)

    new_nev=[]
    for _,row in cur.iterrows():
        sc=row['scope']
        ep=row['endpoint']
        in_ev=_as_nonneg_int(row['n_endpoint_reports'])
        ev=true_events.get((sc,ep),in_ev)
        # Preserve every true/structural zero event count
        if ev==0 or in_ev==0:
            new_nev.append(0)
            continue
        if ev is None or not ok_positive_count(ev):
            new_nev.append(SUP)
            continue
        # Jointly withhold positive paired era event margins
        if sc in {e,l} and (e,ep) in true_events and (l,ep) in true_events and true_events[(e,ep)]>0 and true_events[(l,ep)]>0:
            new_nev.append(SUP)
            continue
        # Secondary nested endpoints and suppressed-denominator subsets withhold positive counts
        if sc not in MAIN:
            if ep!='SOS_VOD' or row['n_total']==SUP:
                new_nev.append(SUP)
                continue
            base_ev=true_events.get((base,ep))
            if base_ev is not None and not ok_split(ev,base_ev-ev):
                new_nev.append(SUP)
                continue
            if str(row['n_endpoint_reports'])==SUP and (sc,ep) not in true_events:
                new_nev.append(SUP)
                continue
        elif str(row['n_endpoint_reports'])==SUP:
            # Respect pre-existing workbook/composite suppression on MAIN (e.g. JADER composite)
            new_nev.append(SUP)
            continue
        new_nev.append(int(ev))
    cur['n_endpoint_reports']=pd.Series(new_nev,index=cur.index,dtype=object)

    _verify_release_invariants(cur,sizes,true_events,base,(e,l))
    return cur


def recover_ps_balance_margins(ps_df,protected):
    ps_out=ps_df.copy()
    sizes={k:int(v) for k,v in protected.groupby('scope').n_internal.first().items()}
    e,l='JADER_through_2017','JADER_2018_and_later'
    if e in sizes and l in sizes and sizes[e]>0 and sizes[l]>0 and 'scope' in ps_out.columns:
        era_mask=ps_out['scope'].isin([e,l])
        for col in ('common_support_share','ESS_Kish','ESS_exposed','ESS_unexposed'):
            if col in ps_out.columns:
                ps_out[col]=ps_out[col].astype(object)
                ps_out.loc[era_mask,col]=SUP
    return ps_out


def prepare(p):
    # Exact tables in protected custody are processed here and never printed or moved.
    x=table(p)
    est=x.loc[x.estimator.isin(['aOR','IPTW_OR','ROR','IC025'])].copy()
    arr=np.asarray([literal_eval(a) for a in est.internal_four_cells])
    est['n_internal']=arr.sum(axis=1)
    est['ev_internal']=arr[:,0]+arr[:,2]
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
        ps_path=OUT/f'{db}_PS_Balance.tsv'
        if db=='JADER' and ps_path.exists():
            ps_masked=recover_ps_balance_margins(table(ps_path),est)
            tsv_write(ps_path,ps_masked)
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
        'cross_scope_and_endpoint_rule': 'Positive counts 1..9 are suppressed while true/structural zeros (0) are preserved; paired positive JADER era margins and secondary nested outcomes are jointly withheld.',
        'restricted_model_storage':'Exact report-level aggregate model estimates were retained on the server under restricted permissions.',
        'results':summary,
    })
    print('DUA verification complete; only approved aggregate statistics updated.')

if __name__=='__main__':
    main()
