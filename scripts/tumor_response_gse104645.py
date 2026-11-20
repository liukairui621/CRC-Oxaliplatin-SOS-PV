"""First-line oxaliplatin tumor objective-response modeling in metastatic colorectal cancer (GSE104645)."""
from collections import Counter, defaultdict
from pathlib import Path
import csv
import gzip
import tempfile
import shutil

import numpy as np
import pandas as pd

from host_liver_and_atlas_transcriptomics import read_annotation
from statistical_estimators import (categorical_design, independent_design, has_binary_separation,
                            json_read, json_write, logit, q_bh, sha, tsv_write, utc)

ROOT = Path.cwd()
ACC = 'GSE104645'
INPUT = ROOT/'data/raw/GSE104645_series_matrix.txt.gz'
PLATFORM = ROOT/'data/raw/GPL6480.annot.gz'
DEST = ROOT/'results/tumor_response_gse104645'
AUDIT = ROOT/'metadata/tumor_response_gse104645'
MAIN = 'SOS_Capillarization_8G'
NOFLT = 'SOS_Capillarization_7G_NoFLT1'
SCOPE_ORDER = ('any_first_line_oxaliplatin','strict_FOLFOX_pair','FOLFOX','FOLFOX+Bev')
RESPONSE = {'complete response':1,'partial response':1,'stable disease':0,'progressive disease':0,
            'cr':1,'pr':1,'sd':0,'pd':0}
FIELDS = {'gender','primary site','1st-line chemotherapy regimens','best response of 1st-line chemotherapy'}
OXL = {'FOLFOX','XELOX','CAPOX','SOX','FOLFOXIRI','OXALIPLATIN'}


def head_and_index(handle, blinded):
    fields={}
    accession=None
    for line in handle:
        if line.startswith('!series_matrix_table_begin'):
            header=next(csv.reader([next(handle)],delimiter='\t'))
            assert header[0]=='ID_REF' and header[1:]==accession and len(set(accession))==len(accession)==193
            assert set(fields)==FIELDS, 'Missing or ambiguous GEO characteristic'
            return fields
        if line.startswith('!Sample_geo_accession'):
            accession=next(csv.reader([line],delimiter='\t'))[1:]
        if not line.startswith('!Sample_characteristics_ch1'):
            continue
        _, *row=next(csv.reader([line],delimiter='\t'))
        name=row[0].partition(':')[0].lower()
        if name not in FIELDS:
            continue
        assert name not in fields and len(row)==193
        if name=='best response of 1st-line chemotherapy':
            if blinded:
                # Eligibility requires a documented analyzable response. Discard the response polarity.
                fields[name]=[x.partition(':')[2].strip().lower() in RESPONSE for x in row]
            else:
                fields[name]=[RESPONSE.get(x.partition(':')[2].strip().lower(),None) for x in row]
        else:
            fields[name]=[x.partition(':')[2].strip() for x in row]
    raise ValueError('GEO matrix header not found')


def make_scope(meta):
    regimen = np.asarray(meta['1st-line chemotherapy regimens'])
    strata = np.array([x.upper().split('+',1)[0].strip() in OXL for x in regimen])
    assert strata.sum()==120
    complete = (np.asarray(meta['best response of 1st-line chemotherapy'],dtype=bool)
                & np.array([x.lower() not in {'','na','n/a','unknown','none','not available','-'} for x in meta['primary site']])
                & np.array([x.lower() not in {'','na','n/a','unknown','none','not available','-'} for x in meta['gender']]))
    first = strata & complete
    grp = {'any_first_line_oxaliplatin':first,
           'strict_FOLFOX_pair':first & np.isin(regimen,['FOLFOX','FOLFOX+Bev']),
           'FOLFOX':first & (regimen=='FOLFOX'),'FOLFOX+Bev':first & (regimen=='FOLFOX+Bev')}
    assert [int(grp[k].sum()) for k in SCOPE_ORDER]==[113,97,54,43]
    return strata,grp


def read_scoring(genes, stage):
    projection={}
    probes=[]
    mapping=read_annotation(PLATFORM)
    with gzip.open(INPUT,'rt') as handle:
        meta=head_and_index(handle,blinded=True)
        ox,group=make_scope(meta)
        row_bucket=defaultdict(list)
        for line in handle:
            if line.startswith('!series_matrix_table_end'):
                break
            probe, _, values=line.partition('\t')
            probe=probe.strip('"')
            symbol=mapping.get(probe)
            if symbol not in genes:
                continue
            values=np.fromstring(values.replace('"',''),sep='\t')
            assert values.shape==(193,)
            if np.all(np.isfinite(values)) and values.var(ddof=1)>0 and values[ox].var(ddof=1)>0:
                row_bucket[symbol].append((probe,values))
        for gene in genes:
            qualified=row_bucket[gene]
            assert {probe for probe,_ in qualified}==set(stage[gene]['eligible_probe_ids']), ('Frozen GPL6480 mismatch',gene)
            projection[gene]=np.mean([data for _,data in qualified],axis=0)
            for probe, data in qualified:
                probes.append({'cohort':ACC,'platform':'GPL6480','gene':gene,'probe_id':probe,
                               'exact_gene_symbol':gene,'positive_variance_N193':data.var(ddof=1)>0,
                               'positive_variance_oxaliplatin_N120':data[ox].var(ddof=1)>0,
                               'weight_in_probe_mean':1/len(qualified)})
    return meta,group,pd.DataFrame(projection),probes


def standardize(a):
    var=a.std(ddof=1)
    assert np.isfinite(var).all() and (var>0).all()
    return (a-a.mean())/var


def genesets():
    panel=json_read('ENTITY_PANEL_LOCK.json')['axes']
    mapping={
        'sinusoidal_capillarization_axis':MAIN,
        'lsec_fenestration_homeostasis_axis':'LSEC_Fenestration_5G',
        'c3_cell_cycle_negative_control':'CellCycle_Ctrl_4G',
        'c3_housekeeping_negative_control':'Housekeeping_Ctrl_3G',
    }
    assert set(mapping)==set(panel)
    axes={name:panel[key] for key,name in mapping.items()}
    gene_l=[gene for group in axes.values() for gene in group]
    assert len(set(gene_l))==len(gene_l)==20
    axes[NOFLT]=[gene for gene in axes[MAIN] if gene!='FLT1']
    assert len(axes[MAIN])==8 and len(axes[NOFLT])==7
    return gene_l,axes


def clinical_effect(values,design,outcome,bev,include_bev,interact=False,original_regimen=False):
    if interact:
        nuisance=categorical_design(design,['gender','primary_site'])
        x,_,dropped=independent_design(np.column_stack([values,bev,values*bev]),nuisance)
        idx=3
    else:
        cats=['gender','primary_site']+(['regimen'] if original_regimen else [])
        nuisance=categorical_design(design,cats,['bev'] if include_bev and not original_regimen else [])
        x,_,dropped=independent_design(values,nuisance)
        idx=1
    return logit(x,outcome,index=idx,sparse=has_binary_separation(x,outcome),collapse=False)|{
        'aliased_nuisance_terms_removed_n':len(dropped)
    }


def quadrant_table(effects, host, axes):
    joined=effects[effects.scope=='any_first_line_oxaliplatin'].merge(
        host[['feature','hedges_g','hedges_g_ci95_low','hedges_g_ci95_high']],
        on='feature',validate='one_to_one'
    )
    out=[]
    for row in joined.to_dict('records'):
        if row['estimate_status']!='ESTIMATED':
            label='INDETERMINATE_ESTIMATION'
            quadrant='NA'
        else:
            up=row['hedges_g']>=0
            tumor_up=row['log_or']>=0
            quadrant=('HOST_POS' if up else 'HOST_NEG')+'__'+('TUMOR_POS' if tumor_up else 'TUMOR_NEG')
            if row['hedges_g_ci95_low']<=0<=row['hedges_g_ci95_high']:
                label='INDETERMINATE_HOST_SIGNAL'
            elif row['log_ci95_halfwidth']>.40:
                label='INDETERMINATE_TUMOR_PRECISION'
            elif up and row['log_ci95_low']>0:
                label='POSITIVE_TUMOR_DEPENDENCY_SIGNAL'
            elif up:
                label='CANDIDATE_NO_POSITIVE_DEPENDENCY_DETECTED'
            else:
                label='HOST_INVERSE_DIRECTION'
        out.append(row|{
            'point_estimate_quadrant':quadrant,'rule_classification':label,'host_stat_unit':'patient',
            'host_primary_n':19,'is_prespecified_main':row['feature']==MAIN,
            'is_control':row['feature'] in ('CellCycle_Ctrl_4G','Housekeeping_Ctrl_3G'),
            'tumor_estimate_role':'per within-denominator score SD, observational response association',
        })
    return out


def main():
    assert not DEST.exists()
    AUDIT.mkdir(parents=True,exist_ok=True)
    scout=json_read('metadata/stage1_scout_summary.json')
    raw_hash={Path(s['path']).name:s['sha256'] for s in scout['inputs'][ACC]}
    assert all(sha(p)==raw_hash[p.name] for p in (INPUT,PLATFORM))
    genes,axes=genesets()
    before,scopes,data,probes=read_scoring(genes,scout['C1_by_cohort_gene'][ACC])
    projections={}
    scales={}
    for scope in scopes:
        z=standardize(data.loc[scopes[scope]])
        a=pd.DataFrame({k:z[v].mean(axis=1) for k,v in axes.items()})
        scales[scope]={f:float(a[f].std(ddof=1)) for f in a}
        projections[scope]=pd.concat([z,standardize(a)],axis=1)
        assert np.allclose(projections[scope].std(ddof=1),1)
    json_write(AUDIT/'tumor_projection_preoutcome.json',{
        'utc':utc(),'dataset':ACC,'analysis_scope_sizes':{k:int(v.sum()) for k,v in scopes.items()},
        'availability_only_for_complete_cases':True,'response_polarity_bound_to_expression':False,
        'stage1_data_hashes':raw_hash,'fixed_genes_and_weights':{k:{g:1/len(v) for g in v} for k,v in axes.items()},
        'axis_unscaled_sd':scales,'original_covariate_fields':['gender','primary site','1st-line chemotherapy regimens'],
        'cis_precision_halfwidth_max_primary_log_or':.40,'probe_map_n':len(probes),
    })
    with gzip.open(INPUT,'rt') as matrix:
        after=head_and_index(matrix,blinded=False)
    eligibility=np.array([x is not None for x in after['best response of 1st-line chemotherapy']])
    assert np.array_equal(eligibility,before['best response of 1st-line chemotherapy'])
    full_y=np.array([-1 if x is None else x for x in after['best response of 1st-line chemotherapy']])
    labels=pd.DataFrame({'gender':before['gender'],'primary_site':before['primary site'],
                         'regimen':before['1st-line chemotherapy regimens']})
    labels['bev']=labels.regimen.str.contains('+Bev',regex=False).astype(int)
    effects=[]
    for scope, mask in scopes.items():
        design=labels.loc[mask]
        y=full_y[mask]
        assert (len(y),int(y.sum()))==dict(zip(SCOPE_ORDER,[(113,66),(97,57),(54,31),(43,26)]))[scope]
        b=design.bev.to_numpy()
        for f in projections[scope]:
            cls='gene' if f in genes else 'prespecified_score'
            base={'scope':scope,'stat_unit':'patient','n_total':len(y),'n_responders':int(y.sum()),'n_nonresponders':len(y)-int(y.sum()),
                  'feature':f,'feature_class':cls,'contrast_scale':'one SD within scope'}
            fixed=projections[scope][f].to_numpy()
            effects.append(base|{'model_role':'adjusted_projection','covariates':'gender; original primary site'+('; bev indicator' if scope in SCOPE_ORDER[:2] else '')}|
                           clinical_effect(fixed,design,y,b,scope in SCOPE_ORDER[:2]))
            if scope==SCOPE_ORDER[0]:
                effects.append(base|{'model_role':'original_regimen_covariate_sensitivity','covariates':'gender; original primary site; original regimen'}|
                               clinical_effect(fixed,design,y,b,False,original_regimen=True))
            if scope=='strict_FOLFOX_pair':
                effects.append(base|{'model_role':'score_by_bev_interaction','covariates':'gender; original primary site; score; bev',
                                     'contrast_scale':'ratio of per-pool-SD response odds ratios, Bev versus FOLFOX'}|
                               clinical_effect(fixed,design,y,b,True,interact=True))
    df=pd.DataFrame(effects)
    q_bh(df,'p_two_sided',['scope','model_role','feature_class'],'bh_q')
    strict=scopes['strict_FOLFOX_pair']
    ss=labels.loc[strict]
    treatment=clinical_effect(ss.bev.to_numpy(),ss,full_y[strict],ss.bev.to_numpy(),False)
    treatment|={'scope':'strict_FOLFOX_pair','n_total':97,'stat_unit':'patient','covariates':'gender; original primary site','model_role':'Bev versus strictly FOLFOX',
                'n_FOLFOX':54,'responses_FOLFOX':31,'n_FOLFOX_Bev':43,'responses_FOLFOX_Bev':26,
                'response_fraction_FOLFOX':31/54,'response_fraction_FOLFOX_Bev':26/43}
    host=pd.read_csv('results/transcriptomics_host_atlas/host_effect_sizes.tsv',sep='\t')
    host=host[host.contrast=='grade3_vs_grade0']
    primary=df[df.model_role=='adjusted_projection']
    quads=quadrant_table(primary,host,axes)
    assert len(quads)==25 and len(df)==150
    with tempfile.TemporaryDirectory(prefix='tumor_g3_',dir=DEST.parent) as tmp:
        q=Path(tmp)/'tables'
        q.mkdir()
        tsv_write(q/'tumor_associations.tsv',df)
        tsv_write(q/'tumor_regimen_comparison.tsv',[treatment])
        tsv_write(q/'B014_safety_quadrants.tsv',quads)
        tsv_write(q/'GPL6480_probe_mapping.tsv',probes)
        json_write(q/'gate3_execution.json',{
            'utc':utc(),'n_total':113,'n_responders':66,'n_nonresponders':47,'prespecified_scope_sizes':{k:int(v.sum()) for k,v in scopes.items()},
            'patient_outcome_binding_passes':1,'external_validation_source_files_opened':[str(INPUT.name),str(PLATFORM.name)],
            'probe_map_and_projections_preceded_response_linkage':True,'frozen_main':MAIN,'funnel_selection_count':0,
            'methods':{'initial':'MLE logistic with Wald 95% CI','separation_or_sparse':'Firth population Jeffreys penalized logistic with Wald 95% CI',
                       'standardization':'First each gene by observed standard deviation within each applicable target subset, scores as equal means, then unit standard deviation. Interaction uses common pooled strict subset units.',
                       'primary_adjustment':'Original gender and primary tumor primary-site categories, plus indicator of first-line bevacizumab.',
                       'safety_quadrant':'Host and tumor coordinates preserve original measures. Host CI spanning zero or tumor log odds CI halfwidth above 0.40 yields indeterminate.'},
            'models_preplanned':len(df)+1,'response_model_estimates':int((df.estimate_status=='ESTIMATED').sum())+int(treatment['estimate_status']=='ESTIMATED'),
        })
        q.rename(DEST)
    print('Gate 3 aggregate tables written; 113 main patients; 6 predefined fitted scopes/roles',flush=True)

if __name__=='__main__':
    main()
