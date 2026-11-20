"""Report-level inputs remain on the server. Exposure and reaction I/O are separate."""
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import re
import unicodedata
import zipfile

import numpy as np
import pandas as pd

from statistical_estimators import MISSING
from pv_lexicon_and_quarters import (ROOT, EN, JP, CRC_EN, CRC_JP, PT_EN, PT_JP,
                       txt_members, metadata_rows, norm_en, quarter_seed, quarter_demo)

DRUGS=('bevacizumab','statins','ACEi_ARB','antiplatelets')
MEDS=DRUGS+('ursodeoxycholic_acid',)
ENDPOINTS=('SOS_VOD','specific_SOS_or_vascular_PT_union','portal_hypertension_all','generic_DILI_separate')
BASE_CATS=('age_group','sex_group','report_era')
JADER_PATH=ROOT/'JADER/pmdacasereport202610.zip'
J_ID,J_VERSION='識別番号','報告回数'
J_AGE,J_SEX,J_YEAR='年齢','性別','報告年度・四半期'
J_GENERIC,J_BRAND,J_REASON='医薬品（一般名）','医薬品（販売名）','使用理由'


def age_era(age):
    if not np.isfinite(age) or not 0<=age<=120:
        return MISSING
    if age<40:
        return 'Age_lt40'
    if age<60:
        return 'Age_40_59'
    if age<70:
        return 'Age_60_69'
    if age<80:
        return 'Age_70_79'
    return 'Age_ge80'


def faers_age(value,unit):
    factors={'YR':1,'DEC':10,'MON':1/12,'WK':7/365.25,'DY':1/365.25,'HR':1/(24*365.25)}
    try:
        known = unit.strip().upper()
        return age_era(float(value)*factors[known])
    except (KeyError,ValueError):
        return MISSING


def jader_age(value):
    value=unicodedata.normalize('NFKC',str(value)).strip()
    d=re.fullmatch(r'(\d{1,3})歳(代|以上|未満)?',value)
    if not d:
        return MISSING
    n=int(d[1])
    if d[2]=='代':
        return age_era(n+5)
    if d[2]=='未満':
        return 'Age_lt40' if n<=40 else MISSING
    if d[2]=='以上':
        return 'Age_ge80' if 80<=n<=120 else MISSING
    return age_era(n)


def sex_group(value):
    value=unicodedata.normalize('NFKC',str(value)).strip().upper()
    if value in {'M','MALE','男','男性'}:
        return 'Male'
    if value in {'F','FEMALE','女','女性'}:
        return 'Female'
    return MISSING


def year_group(value):
    m=re.search(r'(?:19\d\d|20\d\d)',str(value))
    if not m or not 1990<=int(m[0])<=2026:
        return MISSING
    y=int(m[0])
    return 'Through2017' if y<=2017 else '2018_2021' if y<=2021 else '2022_2026'


def cov_bins(age,sex,year):
    return {'age_group':age,'sex_group':sex,'report_era':year}


def read_field(parts,idx,*allowed):
    for key in allowed:
        col=idx.get(key)
        if col is not None and col<len(parts):
            res=parts[col].decode('latin1').strip()
            if res:
                return res
    return ''


def _faers_exposure_quarter(arg):
    q,path,pids=arg
    ox=defaultdict(set)
    drugs=defaultdict(set)
    linked=set()
    result={}
    with zipfile.ZipFile(path) as z:
        members=txt_members(z)
        stream, c = metadata_rows(z,members['DRUG'])
        with stream:
            assert c['primaryid']==0
            names=[c[k] for k in ('drugname','prod_ai') if k in c]
            need=max(names+[c['drug_seq'],c['role_cod']])
            for line in stream:
                pid=line.partition(b'$')[0]
                if pid not in pids:
                    continue
                a=line.rstrip(b'\r\n').split(b'$')
                if len(a)<=need:
                    continue
                text=' '.join(a[k].decode('latin1') for k in names)
                if EN['oxaliplatin'].search(text):
                    ox[pid].add(a[c['drug_seq']])
                drugs[pid].update(d for d in MEDS if EN[d].search(text))
        stream,c=metadata_rows(z,members['INDI'])
        with stream:
            assert c['primaryid']==0
            for line in stream:
                pid=line.partition(b'$')[0]
                if pid not in ox:
                    continue
                a=line.rstrip(b'\r\n').split(b'$')
                if len(a)>max(c['indi_pt'],c['indi_drug_seq']) and a[c['indi_drug_seq']] in ox[pid]:
                    if CRC_EN.fullmatch(a[c['indi_pt']].decode('latin1').strip()):
                        linked.add(pid)
        stream,c=metadata_rows(z,members['DEMO'])
        with stream:
            assert c['primaryid']==0
            for line in stream:
                pid=line.partition(b'$')[0]
                if pid not in linked:
                    continue
                a=line.rstrip(b'\r\n').split(b'$')
                age=faers_age(read_field(a,c,'age'),read_field(a,c,'age_cod'))
                sex=sex_group(read_field(a,c,'sex','gndr_cod'))
                year=year_group(read_field(a,c,'fda_dt'))
                country=read_field(a,c,'occr_country').upper()
                assert country==pids[pid]
                result[pid]=cov_bins(age,sex,year)|{'quarter':q,'US':country=='US'}|{k:int(k in drugs[pid]) for k in MEDS}
    assert set(result)==linked
    return result


def faers_exposure(scout):
    by_q={}
    paths=(ROOT/'FAERS').glob('*.zip')
    for path in sorted(paths):
        m=re.fullmatch(r'faers_ascii_(20\d\dq[1-4])\.zip',path.name,re.I)
        if not m:
            continue
        q=m[1].upper()
        if not '2013Q1'<=q<='2026Q3':
            continue
        assert q not in by_q
        by_q[q]=path
    wanted=set()
    deleted={}
    checks={}
    expected=scout['inputs']['FAERS']['quarter_members_inventory']
    frozen_by_q={item['quarter']:item for item in expected}
    assert len(by_q)==55 and set(by_q)==set(frozen_by_q)
    with ProcessPoolExecutor(max_workers=10) as pool:
        for hits,dels,inv in pool.map(quarter_seed,sorted(by_q.items())):
            q=inv['quarter']
            assert inv['bytes']==frozen_by_q[q]['bytes'] and inv['table_members']==frozen_by_q[q]['table_members']
            wanted.update(hits)
            for case in dels:
                deleted[case]=max(q,deleted.get(case,''))
            with zipfile.ZipFile(by_q[q]) as z:
                checks[q]={'archive':by_q[q].name,'bytes':inv['bytes'],
                           'member_crc32':{kind:f'{z.getinfo(member).CRC:08x}' for kind,member in inv['table_members'].items()}}
        latest={}
        issues=Counter()
        for partial,err in pool.map(quarter_demo,[(q,p,wanted) for q,p in sorted(by_q.items())]):
            issues.update(err)
            for case,obs in partial.items():
                if case not in latest or obs[0]>latest[case][0]:
                    latest[case]=obs
        assert not issues, 'FDA quarterly extraction issues in frozen denominator'
        by_pid=defaultdict(dict)
        for case,(score,pid,country) in latest.items():
            if deleted.get(case,'')>=score[-1]:
                continue
            if re.fullmatch('[A-Z]{2}',country) and country not in {'JP','UN','XX','ZZ'}:
                assert pid not in by_pid[score[-1]]
                by_pid[score[-1]][pid]=country
        eligible={}
        for partial in pool.map(_faers_exposure_quarter,[(q,p,by_pid[q]) for q,p in sorted(by_q.items())]):
            assert not set(eligible)&set(partial)
            eligible.update(partial)
    assert len(eligible)==22663
    data=pd.DataFrame.from_dict(eligible,orient='index').sort_index()
    assert data.US.sum()==3197
    assert {k:int(data[k].sum()) for k in MEDS}=={'bevacizumab':7781,'statins':715,'ACEi_ARB':1174,'antiplatelets':489,'ursodeoxycholic_acid':24}
    assert int(data.loc[data.US,'bevacizumab'].sum())==1090
    return data,by_q,checks


def event_flag_map(dictionary):
    union=set(dictionary['SOS_VOD'])|set(dictionary['noncirrhotic_portal_PT'])|set(dictionary['vascular_liver_PT'])
    return {'SOS_VOD':set(dictionary['SOS_VOD']), 'specific_SOS_or_vascular_PT_union':union,
            'portal_hypertension_all':set(dictionary['portal_hypertension_all']),
            'generic_DILI_separate':set(dictionary['generic_DILI_separate'])}


def inverted_terms(dictionary):
    terms=defaultdict(list)
    for endpoint,labels in event_flag_map(dictionary).items():
        for label in labels:
            terms[label].append(endpoint)
    return terms


def _faers_outcome_quarter(arg):
    _,path,eligible=arg
    endpoint_map=inverted_terms(PT_EN)
    flagged=defaultdict(set)
    reaction_seen=set()
    with zipfile.ZipFile(path) as z:
        stream,c=metadata_rows(z,txt_members(z)['REAC'])
        with stream:
            assert c['primaryid']==0
            for line in stream:
                uid=line.partition(b'$')[0]
                if uid not in eligible:
                    continue
                a=line.rstrip(b'\r\n').split(b'$')
                if len(a)>c['pt']:
                    reaction_seen.add(uid)
                    pt=norm_en(a[c['pt']].decode('latin1'))
                    for ep in endpoint_map.get(pt,[]):
                        flagged[ep].add(uid)
    return flagged,reaction_seen


def faers_outcome(data,paths):
    by_q={q:set(frame.index) for q,frame in data.groupby('quarter',sort=True)}
    records=defaultdict(set)
    seen=set()
    with ProcessPoolExecutor(max_workers=10) as pool:
        jobs=[(q,paths[q],members) for q,members in by_q.items()]
        for flags, rowids in pool.map(_faers_outcome_quarter,jobs):
            for ep,sub in flags.items():
                records[ep].update(sub)
            seen.update(rowids)
    cases=pd.DataFrame({y:data.index.isin(records[y]) for y in ENDPOINTS},index=data.index)
    assert cases.sum().tolist()==[201,334,215,170]
    assert cases.loc[data.US].sum().tolist()==[75,137,116,52]
    return cases,len(seen)


def jader_exposure():
    frames={}
    use=[J_ID,J_VERSION,J_AGE,J_SEX,J_YEAR]
    with zipfile.ZipFile(JADER_PATH) as z:
        checks={'archive':JADER_PATH.name,'bytes':JADER_PATH.stat().st_size,
                'member_crc32':{k:f'{z.getinfo(k).CRC:08x}' for k in ('demo202610.csv','drug202610.csv','reac202610.csv')}}
        with z.open('demo202610.csv') as f:
            demo=pd.read_csv(f,encoding='cp932',usecols=use,dtype={J_ID:str,J_VERSION:int},keep_default_na=False)
        demo=demo.sort_values(J_VERSION,kind='stable').drop_duplicates(J_ID,keep='last').set_index(J_ID)
        latest=demo[J_VERSION]
        linked=set()
        meds=defaultdict(set)
        lookup={}
        use=[J_ID,J_VERSION,J_GENERIC,J_BRAND,J_REASON]
        with z.open('drug202610.csv') as f:
            for block in pd.read_csv(f,encoding='cp932',usecols=use,dtype={J_ID:str,J_VERSION:int},
                                     keep_default_na=False,chunksize=250000):
                block=block.loc[block[J_VERSION].eq(block[J_ID].map(latest))]
                for cid,gn,bn,reason in block[[J_ID,J_GENERIC,J_BRAND,J_REASON]].itertuples(index=False,name=None):
                    pair=(gn,bn)
                    classes=lookup.get(pair)
                    if classes is None:
                        val=gn+' '+bn
                        classes=tuple(k for k in ('oxaliplatin',*MEDS) if JP[k].search(val))
                        lookup[pair]=classes
                    if 'oxaliplatin' in classes and reason and CRC_JP.search(reason):
                        linked.add(cid)
                    if classes:
                        meds[cid].update(d for d in classes if d!='oxaliplatin')
    ordered=sorted(linked)
    assert len(ordered)==12539
    labels=demo.loc[ordered, [J_AGE,J_SEX,J_YEAR]]
    data=pd.DataFrame({
        'age_group':labels[J_AGE].map(jader_age),'sex_group':labels[J_SEX].map(sex_group),
        'report_era':labels[J_YEAR].map(year_group),
        **{k:[int(k in meds[cid]) for cid in ordered] for k in MEDS},
    },index=labels.index)
    assert [int(data[k].sum()) for k in MEDS]==[5836,310,735,256,157]
    return data,latest.loc[ordered],checks


def jader_outcome(data,latest):
    problems=defaultdict(set)
    endpoint_map=inverted_terms(PT_JP)
    seen=set()
    file='reac202610.csv'
    term_col='有害事象'
    with zipfile.ZipFile(JADER_PATH) as z, z.open(file) as f:
        for block in pd.read_csv(f,encoding='cp932',usecols=[J_ID,J_VERSION,term_col],
                                 dtype={J_ID:str,J_VERSION:int},keep_default_na=False,chunksize=250000):
            block=block.loc[block[J_VERSION].eq(block[J_ID].map(latest))]
            for cid,label in block[[J_ID,term_col]].itertuples(index=False,name=None):
                seen.add(cid)
                for ep in endpoint_map.get(label.strip(),[]):
                    problems[ep].add(cid)
    cases=pd.DataFrame({y:data.index.isin(problems[y]) for y in ENDPOINTS},index=data.index)
    assert cases.sum().tolist()==[84,90,54,14]
    return cases,len(seen)
