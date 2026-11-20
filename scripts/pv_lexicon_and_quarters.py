
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import csv
import io
import json
import re
import sys
import time
import zipfile

import os
ROOT = Path(os.environ.get('PV_DATA_ROOT', 'data/pv'))
OUT = Path('results')
# English product/generic stem matches, and Japanese generic or common brand stems.
CLASSES = {
    'oxaliplatin': (r'OXALIPLATIN[A-Z]*|ELOXATIN|ELOPLAT|LOHP|L-OHP|OXALIPLATINE', r'オキサリプラチン|エルプラット'),
    'bevacizumab': (r'BEVACIZUMAB[A-Z-]*|AVASTIN|MVASI|ZIRABEV|ALYMSYS|VEGZELMA|AVZIVI', r'ベバシズマブ|アバスチン'),
    'statins': (r'(?:ATORVA|ROSUVA|SIMVA|PRAVA|PITAVA|FLUVA|LOVA|CERIVA)STATIN|LIPITOR|CRESTOR|ZOCOR|PRAVACHOL|LIVALO|LESCOL|MEVACOR|BAYCOL', r'(?:アトルバ|ロスバ|シンバ|プラバ|ピタバ|フルバ|ロバ)スタチン|リピトール|クレストール|リポバス|メバロチン|リバロ|ローコール'),
    'ACEi_ARB': (r'[A-Z]+(?:PRIL|SARTAN)|COZAAR|DIOVAN|MICARDIS|ATACAND|BENICAR|AVAPRO|EDARBI|VASOTEC|ALTACE|PRINIVIL|ZESTRIL|CAPOTEN|COVERSYL|TRIATEC|ENTRESTO', r'ロサルタン|バルサルタン|テルミサルタン|カンデサルタン|オルメサルタン|イルベサルタン|アジルサルタン|エナラプリル|イミダプリル|リシノプリル|カプトプリル|ペリンドプリル|テモカプリル|ベナゼプリル|アラセプリル|デラプリル|コザール|ディオバン|ミカルディス|ブロプレス|オルメテック|アバプロ|イルベタン|アジルバ|レニベース|タナトリル|ロンゲス|カプトリル|コバシル|エースコール|チバセン|セタプリル|アデカット|エンレスト'),
    'antiplatelets': (r'ASPIRIN|ACETYLSALICYLIC ACID|CLOPIDOGREL|PRASUGREL|TICAGRELOR|TICLOPIDINE|CILOSTAZOL|DIPYRIDAMOLE|CANGRELOR|PLAVIX|EFFIENT|BRILINTA|PLETAL|TICLID|PERSANTINE|KENGREAL|AGGRENOX|TICAGRELOR', r'アスピリン|バイアスピリン|バファリン|クロピドグレル|プラビックス|プラスグレル|エフィエント|チカグレロル|ブリリンタ|チクロピジン|パナルジン|シロスタゾール|プレタール|ジピリダモール|ペルサンチン'),
    'defibrotide': (r'DEFIBROTIDE|DEFITELIO', r'デフィブロチド|デファイテリオ|デフィテリオ'),
    'ursodeoxycholic_acid': (r'URSODIOL|URSODEOXYCHOLIC ACID|URSO|ACTIGALL', r'ウルソデオキシコール酸|ウルソ'),
}
EN = {k: re.compile(r'\b(?:' + v[0] + r')\b', re.I) for k,v in CLASSES.items()}
JP = {k: re.compile(v[1]) for k,v in CLASSES.items()}
CRC_EN = re.compile(r'^(?:metastatic )?(?:colorectal|colo-rectal|colon|rectal|rectosigmoid|sigmoid colon|ascending colon|descending colon|transverse colon|caecal|cecal|large intestine) (?:cancer|carcinoma|adenocarcinoma|malignant neoplasm)(?: (?:metastatic|recurrent|stage (?:i|ii|iii|iv)))?$|^malignant neoplasm of (?:colon|rectum|rectosigmoid junction|caecum)$', re.I)
CRC_JP = re.compile(r'(?:大腸|結腸|直腸|盲腸|直腸Ｓ状部)(?:癌|がん|ガン|腺癌|腺がん|悪性新生物|悪性腫瘍)')
PT_EN = {
    'SOS_VOD': ['sinusoidal obstruction syndrome', 'hepatic sinusoidal obstruction syndrome', 'veno-occlusive liver disease', 'hepatic veno-occlusive disease', 'venoocclusive liver disease'],
    'portal_hypertension_all': ['portal hypertension', 'non-cirrhotic portal hypertension', 'noncirrhotic portal hypertension', 'idiopathic portal hypertension'],
    'noncirrhotic_portal_PT': ['non-cirrhotic portal hypertension', 'noncirrhotic portal hypertension', 'idiopathic portal hypertension'],
    'splenomegaly': ['splenomegaly'],
    'platelet_decrease': ['thrombocytopenia', 'platelet count decreased'],
    'vascular_liver_PT': ['hepatic vascular disorder', 'hepatic vascular injury', 'porto-sinusoidal vascular disorder', 'nodular regenerative hyperplasia', 'hepatic peliosis', 'peliosis hepatis', 'hepatic sinusoidal dilatation', 'sinusoidal dilatation'],
    'generic_DILI_separate': ['drug-induced liver injury', 'drug induced liver injury'],
}
PT_JP = {
    'SOS_VOD': ['静脈閉塞性肝疾患', '肝類洞閉塞症候群', '類洞閉塞症候群', '肝類洞閉塞症', '肝小静脈閉塞症', '肝小静脈閉塞性疾患', '肝静脈閉塞性疾患', '肝静脈閉塞症', '肝中心静脈閉塞症', '肝中心静脈閉塞性疾患', '肝静脈閉塞性病変'],
    'portal_hypertension_all': ['門脈圧亢進症', '門脈圧亢進', '非肝硬変性門脈圧亢進症', '非硬変性門脈圧亢進症', '特発性門脈圧亢進症'],
    'noncirrhotic_portal_PT': ['非肝硬変性門脈圧亢進症', '非硬変性門脈圧亢進症', '特発性門脈圧亢進症'],
    'splenomegaly': ['脾腫', '脾腫大'],
    'platelet_decrease': ['血小板減少症', '血小板数減少', '血小板減少'],
    'vascular_liver_PT': ['門脈類洞血管障害', '肝血管障害', '肝血管損傷', '結節性再生性過形成', '結節性再生性肝過形成', '肝結節性再生性過形成', '肝紫斑病', '肝紫斑症', '肝類洞拡張', '類洞拡張'],
    'generic_DILI_separate': ['薬物性肝障害', '薬剤性肝障害'],
}
OX_FAST = re.compile(rb'OXALIPLAT|ELOXAT|ELOPLAT|L-?OHP', re.I)

def norm_en(x):
    return ' '.join(x.lower().strip().split())

def txt_members(z):
    return {m: next(n for n in z.namelist() if re.search(r'(?:^|/)'+m+r'\d{2}Q[1-4](?:_new)?\.TXT$',n,re.I)) for m in ('DEMO','DRUG','REAC','INDI')}

def metadata_rows(z, member):
    f = z.open(member)
    hdr = next(f).strip().lower().split(b'$')
    return f, {k.decode('ascii'): i for i,k in enumerate(hdr)}

def quarter_seed(q_file):
    quarter, p = q_file
    hits = set()
    with zipfile.ZipFile(p) as z:
        members = txt_members(z)
        with z.open(members['DRUG']) as f:
            hdr = next(f).strip().lower().split(b'$')
            pos = {k.decode('ascii'): i for i,k in enumerate(hdr)}
            names = [pos[k] for k in ('drugname','prod_ai') if k in pos]
            for line in f:
                if not OX_FAST.search(line):
                    continue
                a = line.split(b'$')
                if len(a) > max(names) and any(EN['oxaliplatin'].search(a[i].decode('latin1')) for i in names):
                    hits.add(a[pos['caseid']])
        deleted = set()
        delete_members = [n for n in z.namelist() if re.search(r'delet.*\.txt$', n, re.I)]
        for n in delete_members:
            with z.open(n) as f:
                for ln in f:
                    value = ln.strip().split(b'$')[0].strip()
                    if value.isdigit():
                        deleted.add(value)
        manifest = {
            'quarter': quarter, 'archive': str(p), 'bytes': p.stat().st_size,
            'table_members': members, 'delete_members': delete_members,
            'delete_list_unique_caseids': len(deleted), 'oxaliplatin_candidate_caseids': len(hits),
        }
    return hits, deleted, manifest

def quarter_demo(args):
    quarter, p, wanted = args
    latest, fields = {}, Counter()
    with zipfile.ZipFile(p) as z:
        file, c = metadata_rows(z, txt_members(z)['DEMO'])
        with file:
            for line in file:
                a = line.split(b'$', 4)
                if len(a) < 3:
                    fields['malformed_short_demo'] += 1
                    continue
                if a[c['caseid']] not in wanted:
                    continue
                row = line.rstrip(b'\r\n').split(b'$')
                if len(row) <= max(c['fda_dt'],c['caseversion'],c['primaryid'],c['caseid']):
                    fields['malformed_target_demo'] += 1
                    continue
                cid,pid = row[c['caseid']],row[c['primaryid']]
                version = row[c['caseversion']]
                if not version.isdigit():
                    fields['missing_target_caseversion'] += 1
                score = (int(version) if version.isdigit() else 0, row[c['fda_dt']], int(pid) if pid.isdigit() else -1, quarter)
                if cid not in latest or score > latest[cid][0]:
                    latest[cid] = (score,pid,row[c['occr_country']].decode('latin1').strip().upper() if 'occr_country' in c and len(row)>c['occr_country'] else '')
    return latest,dict(fields)

def quarter_margins(args):
    quarter, p, pids = args
    ox, other, crc, linked_crc = {}, defaultdict(set), set(), set()
    events, term_seen = defaultdict(set), Counter()
    with zipfile.ZipFile(p) as z:
        members = txt_members(z)
        f,c = metadata_rows(z,members['DRUG'])
        with f:
            assert c['primaryid'] == 0
            names = [c[k] for k in ('drugname','prod_ai') if k in c]
            needed = max(names + [c['drug_seq'],c['role_cod']])
            for line in f:
                pid = line.partition(b'$')[0]
                if pid not in pids:
                    continue
                a = line.rstrip(b'\r\n').split(b'$')
                if len(a) <= needed:
                    continue
                text = ' '.join(a[i].decode('latin1') for i in names)
                roles, seqs = ox.setdefault(pid, (set(),set())) if EN['oxaliplatin'].search(text) else (None,None)
                if roles is not None:
                    roles.add(a[c['role_cod']].decode('latin1'))
                    seqs.add(a[c['drug_seq']])
                for key,r in EN.items():
                    if key != 'oxaliplatin' and r.search(text):
                        other[pid].add(key)
        f,c = metadata_rows(z,members['INDI'])
        with f:
            assert c['primaryid'] == 0
            for line in f:
                pid = line.partition(b'$')[0]
                if pid not in ox:
                    continue
                a = line.rstrip(b'\r\n').split(b'$')
                if len(a) > c['indi_pt'] and CRC_EN.fullmatch(a[c['indi_pt']].decode('latin1').strip()):
                    crc.add(pid)
                    if a[c['indi_drug_seq']] in ox[pid][1]:
                        linked_crc.add(pid)
        pt_lookup = {s for labels in PT_EN.values() for s in labels}
        f,c = metadata_rows(z,members['REAC'])
        with f:
            assert c['primaryid'] == 0
            for line in f:
                pid = line.partition(b'$')[0]
                if pid not in ox:
                    continue
                a = line.rstrip(b'\r\n').split(b'$')
                if len(a) > c['pt']:
                    term = norm_en(a[c['pt']].decode('latin1'))
                    if term in pt_lookup:
                        events[pid].add(term)
    return ox, other, crc, linked_crc, events, term_seen

def output_margins(ox, other, crc, linked_crc, events, cats, primary_code):
    roles = Counter(r for rs,_ in ox.values() for r in rs)
    return {
        'report_n_any_role': len(ox), 'report_n_primary_suspect': roles[primary_code],
        'report_n_by_oxaliplatin_role_nonexclusive': dict(roles),
        'report_n_CRC_indication_any_drug': len(crc), 'report_n_CRC_indication_same_oxaliplatin_drug': len(linked_crc),
        'event_case_margins': {scope: event_margins(events, cats, ids) for scope, ids in (
            ('CRC_indication_same_drug', linked_crc),)},
        'concurrent_reported_drug_margins': {scope: {c:sum(c in other.get(k,()) for k in ids)
            for c in CLASSES if c!='oxaliplatin'} for scope, ids in (
            ('CRC_indication_same_drug',linked_crc),)},
    }

def event_margins(events, cats, universe):
    total = Counter()
    terms = Counter()
    for cid, labels in events.items():
        if cid not in universe:
            continue
        terms.update(labels)
        marks = {k for k,values in cats.items() if labels.intersection(values)}
        total.update(marks)
        if {'splenomegaly','platelet_decrease'} <= marks:
            total['splenomegaly_and_platelet_decrease'] += 1
        if marks & {'SOS_VOD','noncirrhotic_portal_PT','vascular_liver_PT'}:
            total['specific_SOS_or_vascular_PT_union'] += 1
    return {
        'counts': {k: total[k] for k in list(cats)+['splenomegaly_and_platelet_decrease','specific_SOS_or_vascular_PT_union']},
        'exact_term_report_counts': dict(sorted(terms.items())),
    }

def faers():
    by_q = defaultdict(list)
    for fp in (ROOT/'FAERS').glob('*.zip'):
        m = re.fullmatch(r'faers_ascii_(20\d\dq[1-4])\.zip', fp.name, re.I)
        if m and '2013Q1' <= m.group(1).upper() <= '2026Q3':
            by_q[m.group(1).upper()].append(fp)
    expected = {f'{y}Q{q}' for y in range(2013,2027) for q in range(1,5) if (y,q) <= (2026,3)}
    assert all(len(v) == 1 for v in by_q.values()), 'Duplicate quarterly archives'
    quarters = [(q, ps[0]) for q,ps in sorted(by_q.items())]
    inventory, wanted, deleted = [], set(), {}
    with ProcessPoolExecutor(max_workers=10) as pool:
        for hits,dels,item in pool.map(quarter_seed,quarters):
            wanted.update(hits)
            deleted.update(dict.fromkeys(dels,item['quarter']))
            inventory.append(item)
        publish('faers_inventory', {'quarters':inventory,'quarter_n':len(quarters),'missing_quarters':sorted(expected-set(by_q)),
            'source_oxaliplatin_candidate_caseids':len(wanted)})
        print('FAERS candidate-case pass complete',len(quarters),len(wanted),flush=True)
        latest, issues = {}, Counter()
        for partial,counts in pool.map(quarter_demo,[(q,p,wanted) for q,p in quarters]):
            issues.update(counts)
            for cid, item in partial.items():
                if cid not in latest or item[0] > latest[cid][0]:
                    latest[cid] = item
        winning = defaultdict(set)
        deleted_n = 0
        countries = {}
        for cid,(score,pid,country) in latest.items():
            if deleted.get(cid,'') >= score[-1]:
                deleted_n += 1
                continue
            countries[pid] = country
            if re.fullmatch(r'[A-Z]{2}',country) and country not in {'JP','XX','UN','ZZ'}:
                winning[score[-1]].add(pid)
        print('FAERS latest eligible reports',sum(map(len,winning.values())),flush=True)
        ox, combos, crc, linked, events, term_seen = {}, {}, set(), set(), {}, Counter()
        for o,c,d,l,e,t in pool.map(quarter_margins,[(q,p,winning[q]) for q,p in quarters if winning[q]]):
            assert not set(ox).intersection(o), 'Duplicate PRIMARYID across selected quarters'
            ox.update(o); combos.update(c); crc.update(d); linked.update(l); events.update(e); term_seen.update(t)
    assert linked <= crc <= set(ox)
    def country_summary(keys):
        return output_margins({k:ox[k] for k in keys}, combos, crc & keys, linked & keys, events, PT_EN, 'PS')
    distinct = {k for k in ox if re.fullmatch(r'[A-Z]{2}',countries[k]) and countries[k] not in {'JP','XX','UN'}}
    return {
        'country_field': 'DEMO.occr_country occurrence country, no substitution of reporter country',
        'country_code_counts_OX': dict(Counter(country or 'MISSING' for country in countries.values())),
        'country_margins': {'known_non_JP':country_summary(distinct), 'US_occurrence_only':country_summary({k for k in distinct if countries[k]=='US'})},
        'source': str(ROOT/'FAERS'), 'window': ['2013Q1','2026Q3'], 'quarter_n':len(quarters),
        'missing_quarters': sorted(expected-set(by_q)), 'report_unit':'CASEID (not patient)',
        'dedup_rule':'Global max CASEVERSION, FDA_DT, numeric PRIMARYID then release quarter; applicable supplied delete lists; retain latest selected PRIMARYID drug/INDI/REAC rows.',
        'source_oxaliplatin_candidate_caseids':len(wanted),'candidate_caseids_with_DEMO':len(latest),
        'candidate_deleted_latest':deleted_n,'latest_report_without_oxaliplatin':sum(map(len,winning.values()))-len(ox),
        'source_issues':dict(issues),
        'PT_lookup_requested':PT_EN,'oxaliplatin_name_rule':EN['oxaliplatin'].pattern,
        'drug_class_rules':{k:r.pattern for k,r in EN.items()},'CRC_indication_rule':CRC_EN.pattern,
    }

def jader():
    import pandas as pd
    zpath = ROOT/'JADER/pmdacasereport202610.zip'
    id_col,ver_col = '識別番号','報告回数'
    drug_cols = ['医薬品の関与','医薬品（一般名）','医薬品（販売名）','使用理由']
    event_col = '有害事象'
    ox, combos, crc, linked, events, term_seen = {}, defaultdict(set), set(), set(), defaultdict(set), Counter()
    with zipfile.ZipFile(zpath) as z:
        with z.open('demo202610.csv') as f:
            demo = pd.read_csv(f,encoding='cp932',dtype={id_col:str,ver_col:int},usecols=[id_col,ver_col],keep_default_na=False)
        assert demo[id_col].str.len().gt(0).all()
        versions = demo.groupby(id_col,sort=False)[ver_col].max()
        counts = Counter()
        lookup = {}
        with z.open('drug202610.csv') as f:
            for block in pd.read_csv(f,encoding='cp932',dtype={ver_col:int},usecols=[id_col,ver_col,*drug_cols],keep_default_na=False,chunksize=250000):
                counts['drug_rows'] += len(block)
                block = block.loc[block[ver_col].eq(block[id_col].map(versions))]
                counts['latest_drug_rows'] += len(block)
                for cid, role, gn,bn,indi in block[[id_col,*drug_cols]].itertuples(index=False,name=None):
                    pair = (gn,bn)
                    cl = lookup.get(pair)
                    if cl is None:
                        text = gn+' '+bn
                        cl = tuple(c for c,r in JP.items() if r.search(text))
                        lookup[pair] = cl
                    is_crc = bool(indi and CRC_JP.search(indi))
                    if is_crc:
                        crc.add(cid)
                    if 'oxaliplatin' in cl:
                        ox.setdefault(cid,(set(),set()))[0].add(role)
                        if is_crc:
                            linked.add(cid)
                    co = set(cl).difference(['oxaliplatin'])
                    if co:
                        combos[cid].update(co)
        crc.intersection_update(ox)
        pt_lookup = {s for labels in PT_JP.values() for s in labels}
        with z.open('reac202610.csv') as f:
            for block in pd.read_csv(f,encoding='cp932',dtype={ver_col:int},usecols=[id_col,ver_col,event_col],keep_default_na=False,chunksize=250000):
                counts['reac_rows'] += len(block)
                block = block.loc[block[id_col].isin(linked) & block[ver_col].eq(block[id_col].map(versions))]
                for cid, label in block[[id_col,event_col]].itertuples(index=False,name=None):
                    term = label.strip()
                    if term in pt_lookup:
                        events[cid].add(term)
        names = {n.filename:n.file_size for n in z.infolist()[:4]}
    assert linked <= crc <= set(ox)
    return {
        'source':str(zpath),'source_bytes':zpath.stat().st_size,'release':'202610','zip_csv_uncompressed_bytes':names,'encoding':'cp932',
        'report_unit':'JADER identifier (not patient)','dedup_rule':'Maximum numeric report version per DEMO identifier, DRUG/REAC same version only',
        'demo_rows':len(demo),'unique_report_identifiers':len(versions), 'source_independent_country':'Japan',
        'source_counts':dict(counts),'PT_lookup_requested':PT_JP,
        'drug_class_rules':{k:r.pattern for k,r in JP.items()}, 'CRC_indication_rule':CRC_JP.pattern,
        **output_margins(ox,combos,crc,linked,events,PT_JP,'被疑薬'),
    }

def publish(name, result):
    tmp = OUT/(name+'.tmp')
    tmp.write_text(json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    tmp.replace(OUT/(name+'.json'))

if __name__ == '__main__':
    start = time.monotonic()
    name = sys.argv[1]
    obj = {'faers':faers,'jader':jader}[name]()
    obj.update(elapsed_seconds=round(time.monotonic()-start,2),association_count=0,model_count=0)
    publish(name+'_marginal_counts',obj)
    print(name,'margins complete',obj['elapsed_seconds'],flush=True)

