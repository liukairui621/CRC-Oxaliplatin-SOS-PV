import os
"""Host liver biopsy (GSE32384), healthy liver endothelial atlas (HLiCA), and sorted colorectal tumor fraction (GSE39396) analyses."""
from collections import Counter, defaultdict
from itertools import combinations, islice, product
from pathlib import Path
import csv
import gzip
import hashlib
import json
import math
import re
import shutil
import subprocess
import tempfile

import h5py
import numpy as np
import pandas as pd
from scipy import integrate, optimize, special, stats
from scipy.sparse import csr_matrix

PROJECT = Path.cwd()
RAW = PROJECT / 'data/raw'
RESULTS = PROJECT / 'results/transcriptomics_host_atlas'
PLOT_DATA = PROJECT / 'plot_data/transcriptomics_host_atlas'
ATLAS = Path(os.environ.get('HLICA_ENDOTHELIAL_H5AD', 'data/raw/HLiCA_Endothelial_confirmed_counts.h5ad'))
AXIS_NAMES = {
    'sinusoidal_capillarization_axis': 'SOS_Capillarization_8G',
    'lsec_fenestration_homeostasis_axis': 'LSEC_Fenestration_5G',
    'c3_cell_cycle_negative_control': 'CellCycle_Ctrl_4G',
    'c3_housekeeping_negative_control': 'Housekeeping_Ctrl_3G',
}
MAIN = 'SOS_Capillarization_8G'
NO_FLT1 = 'SOS_Capillarization_7G_NoFLT1'
HOMEOSTASIS = 'LSEC_Fenestration_5G'
CONTROLS = ('CellCycle_Ctrl_4G', 'Housekeeping_Ctrl_3G')
EXPECTED_POOLS = (
    'CD34 VWF PECAM1 PLVAP TIE1 ESM1 FLT1 THBS1',
    'STAB2 FCGR2B LYVE1 CLEC4G DNASE1L3',
    'MKI67 TOP2A PCNA CCNB1',
    'RPLP0 RPS27A ACTB',
)
HOST_CONTRASTS = (
    ('grade3_vs_grade0', ('grade0',), 'frozen_primary'),
    ('grade3_vs_combined_reference', ('grade0', 'untreated'), 'prespecified_auxiliary'),
    ('grade3_vs_untreated', ('untreated',), 'prespecified_auxiliary'),
)
LSEC = {'Periportal LSEC', 'Central Venous LSEC'}
NON_LSEC = {'Hepatic Artery', 'Portal Vein', 'Vascular Endothelial Cell'}
SEED = 20261118


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as src:
        for block in iter(lambda: src.read(2**20), b''):
            digest.update(block)
    return digest.hexdigest()


def metadata(path):
    rows = defaultdict(list)
    for line in path:
        if line.startswith('!series_matrix_table_begin'):
            header = next(csv.reader([next(path)], delimiter='\t'))
            assert header[0] == 'ID_REF'
            assert header[1:] == rows['!Sample_geo_accession'][0]
            assert len(header[1:]) == len(set(header[1:]))
            return rows, len(header) - 1
        if line.startswith('!Sample_'):
            f, *row = next(csv.reader([line], delimiter='\t'))
            rows[f].append(row)
    raise ValueError('Missing matrix boundary')


def host_groups(meta):
    titles = meta['!Sample_title'][0]
    sources = meta['!Sample_source_name_ch1'][0]
    groups = []
    for title, source in zip(titles, sources, strict=True):
        if re.search(r'grade\s*3\b', title, re.I):
            assert 'short' in source.lower()
            groups.append('grade3')
        elif re.search(r'grade\s*0\b', title, re.I):
            assert 'long' in source.lower()
            groups.append('grade0')
        else:
            assert 'control' in title.lower()
            groups.append('untreated')
    assert Counter(groups) == {'grade3': 9, 'grade0': 10, 'untreated': 5}
    assert len(set(titles)) == 24
    return np.array(groups)


def facs_groups(meta):
    characteristics = {
        line[0].partition(':')[0]: [item.partition(':')[2].strip() for item in line]
        for line in meta['!Sample_characteristics_ch1']
    }
    patients = characteristics['individual']
    markers = np.char.upper(np.array(characteristics['marker']))
    blocks = {label: i for i, label in enumerate(dict.fromkeys(patients))}
    block = np.array([blocks[x] for x in patients])
    assert Counter(markers) == {'CD31': 6, 'EPCAM': 6, 'CD45': 6, 'FAP': 6}
    assert len(blocks) == 6 and len(set(zip(block, markers))) == 24
    return block, markers


def read_annotation(path):
    annotations = defaultdict(set)
    with gzip.open(path, 'rt') as stream:
        for line in stream:
            if line.startswith('ID\t'):
                gene_col = line.rstrip().split('\t').index('Gene symbol')
                break
        else:
            raise ValueError('Platform has no Gene symbol field')
        for line in stream:
            cols = line.rstrip('\n\r').split('\t')
            if len(cols) > gene_col:
                symbol = cols[gene_col]
                # Whole-field gene symbol match; composite annotation and controls are excluded.
                if re.fullmatch(r'[A-Z][A-Z0-9.-]*', symbol) and cols[0] not in {'','---'}:
                    annotations[cols[0]].add(symbol)
    return {probe: next(iter(names)) for probe, names in annotations.items() if len(names) == 1}


def read_array(accession, platform, genes, scout, emit_probes):
    mapping = read_annotation(RAW / f'{platform}.annot.gz')
    valid = defaultdict(list)
    probe_rows = []
    with gzip.open(RAW / f'{accession}_series_matrix.txt.gz', 'rt') as stream:
        meta, n = metadata(stream)
        design = host_groups(meta) if accession == 'GSE32384' else facs_groups(meta)
        for line in stream:
            if line.startswith('!series_matrix_table_end'):
                break
            probe, _, expression = line.partition('\t')
            probe = probe.strip('"')
            gene = mapping.get(probe)
            if gene is None:
                continue
            fields = expression.rstrip().replace('"', '').split('\t')
            if len(fields) != n or any(not x or x.lower() in {'na','null','nan'} for x in fields):
                continue
            values = np.array(fields, dtype=float)
            variance = float(values.var(ddof=1))
            if not np.all(np.isfinite(values)) or variance <= 0:
                continue
            valid[gene].append((probe, values))
            if gene in genes:
                probe_rows.append({'cohort': accession, 'platform': platform, 'gene': gene,
                                   'probe_id': probe, 'exact_symbol': gene, 'n_finite': n,
                                   'variance_full_array_cohort': variance, 'weight_in_gene_mean': None})
    rows = []
    for gene, entries in sorted(valid.items()):
        probes = [p for p, _ in entries]
        assert len(probes) == len(set(probes))
        expected = scout.get(gene)
        if gene in genes:
            assert expected is not None and set(probes) == set(expected['eligible_probe_ids']), (accession, gene, 'Stage 1 probe mismatch')
        rows.append((gene, np.mean([v for _, v in entries], axis=0)))
    for entry in probe_rows:
        entry['weight_in_gene_mean'] = 1 / len(valid[entry['gene']])
    emit_probes.extend(sorted(probe_rows, key=lambda r: (r['gene'], r['probe_id'])))
    mat = pd.DataFrame(dict(rows), index=range(n)).T
    assert set(genes) <= set(mat.index)
    assert (mat.loc[genes].var(axis=1, ddof=1) > 0).all()
    # Remove any cancellation-induced constant rows in the genome-wide background.
    return mat.loc[mat.var(axis=1, ddof=1) > 0], design


def effect_vectors(values, axes):
    dev = values.std(axis=0, ddof=1)
    assert (dev > 0).all()
    z = (values - values.mean(axis=0)) / dev
    return pd.concat([values, pd.DataFrame({name: z.loc[:, members].mean(axis=1)
                                          for name, members in axes.items()})], axis=1)


def feature_class(name, axes):
    return 'derived_score' if name == NO_FLT1 else 'frozen_axis' if name in axes else 'gene'


def family_bh(frame, p_col, group_cols, q_col):
    frame[q_col] = np.nan
    for _, part in frame.groupby(group_cols, sort=False, dropna=False):
        good = part.loc[part[p_col].notna(), p_col]
        if len(good):
            frame.loc[good.index, q_col] = stats.false_discovery_control(good.to_numpy(), method='bh')


def nct_delta_ci(t_observed, df, factor):
    """Invert the noncentral-t CDF on the population standardized effect."""
    # For V ~ chi-square(df), F(t; ncp) = E[Phi(t*sqrt(V/df) - ncp)].
    # Integrate the exact distribution to avoid noncentral-t extreme-tail NaNs.
    power = df / 2 - 1
    log_normalizer = (df / 2) * math.log(2) + math.lgamma(df / 2)

    def cdf(ncp):
        def integrand(v):
            log_density = power*math.log(v) - v/2 - log_normalizer
            conditional = special.ndtr(t_observed * math.sqrt(v/df) - ncp)
            return math.exp(log_density) * conditional
        return integrate.quad(integrand, 0, np.inf, epsabs=1e-10, epsrel=1e-10)[0]

    width = abs(t_observed)*2 + 12
    low = optimize.brentq(lambda x: cdf(x) - .975, -width, width, xtol=1e-10)
    high = optimize.brentq(lambda x: cdf(x) - .025, -width, width, xtol=1e-10)
    return low * factor, high * factor


def host_row(a, b):
    n1, n0 = len(a), len(b)
    df = n1 + n0 - 2
    pooled_sd = np.sqrt(((n1 - 1) * a.var(ddof=1) + (n0 - 1) * b.var(ddof=1)) / df)
    assert pooled_sd > 0
    diff = a.mean() - b.mean()
    d = diff / pooled_sd
    factor = np.sqrt(1/n1 + 1/n0)
    low, high = nct_delta_ci(d / factor, df, factor)
    j = math.exp(special.gammaln(df/2) - .5 * math.log(df/2) - special.gammaln((df-1)/2))
    method = 'exact' if len(np.unique(np.r_[a, b])) == n1+n0 else 'asymptotic_tie_corrected'
    u = stats.mannwhitneyu(a, b, alternative='two-sided',
                           method='exact' if method == 'exact' else 'asymptotic')
    return {'mean_grade3': a.mean(), 'mean_reference': b.mean(), 'mean_difference': diff,
            'cohen_d': d, 'cohen_d_ci95_low': low, 'cohen_d_ci95_high': high, 'hedges_g': j*d,
            'hedges_g_ci95_low': low, 'hedges_g_ci95_high': high, 'hedges_g_bias_correction_J': j,
            'mann_whitney_u': u.statistic, 'wilcoxon_rank_sum_p': u.pvalue, 'wilcoxon_method': method,
            'ci_method': 'exact noncentral t inversion for the shared population SMD estimated by d and bias-corrected g'}


def score_columns(data):
    return data.loc[:, [MAIN, NO_FLT1, *CONTROLS]].to_numpy(dtype=float)


def exact_c3(values, is_grade3, contrast, role):
    """Full shared-label enumeration for fixed scores, in bounded memory."""
    n = len(values)
    n_a = int(np.sum(is_grade3))
    n_b = n - n_a
    vals = values - values.mean(axis=0)
    total = vals.sum(axis=0)
    total_squares = np.einsum('ij,ij->j', vals, vals)

    def d_from_sums(sums):
        means = sums/n_a - (total-sums)/n_b
        within = np.maximum(total_squares - sums**2/n_a - (total-sums)**2/n_b, 0)
        if np.any(within <= 0):
            raise ValueError('Undefined pooled dispersion for a permuted axis')
        return means / np.sqrt(within/(n-2))

    combinations_to_test = np.array([(0,2),(0,3),(1,2),(1,3)])
    a, b = combinations_to_test.T
    observed = d_from_sums(vals[is_grade3].sum(axis=0))
    magnitude = np.abs(observed[a]) - np.abs(observed[b])
    directional = observed[a] - observed[b]
    right, two, signed_right, signed_two = (np.zeros(len(a), dtype=np.int64) for _ in range(4))
    iterator = combinations(range(n), n_a)
    n_enum = 0
    while chunk := tuple(islice(iterator, 16384)):
        indices = np.asarray(chunk, dtype=np.intp)
        effects = d_from_sums(vals[indices].sum(axis=1))
        abs_delta = np.abs(effects[:, a]) - np.abs(effects[:, b])
        signed_delta = effects[:, a] - effects[:, b]
        right += np.count_nonzero(abs_delta >= magnitude - 1e-11, axis=0)
        two += np.count_nonzero(np.abs(abs_delta) >= np.abs(magnitude) - 1e-11, axis=0)
        signed_right += np.count_nonzero(signed_delta >= directional - 1e-11, axis=0)
        signed_two += np.count_nonzero(np.abs(signed_delta) >= np.abs(directional) - 1e-11, axis=0)
        n_enum += len(indices)
    assert n_enum == math.comb(n, n_a)
    names = [MAIN, NO_FLT1, *CONTROLS]
    return [
        {'cohort': 'GSE32384', 'contrast': contrast, 'contrast_role': role, 'stat_unit': 'patient',
         'n_total': n, 'n_grade3': n_a, 'n_reference': n_b,
         'target_score': names[ta], 'control_score': names[co], 'target_cohen_d': observed[ta],
         'control_cohen_d': observed[co], 'delta_abs_d': magnitude[i],
         'p_diff_exact_two_sided': two[i]/n_enum, 'p_diff_exact_one_sided_target_greater': right[i]/n_enum,
         'c3_meets_delta_and_two_sided_p': bool(magnitude[i] >= .05 and two[i]/n_enum < .05),
         'n_permutations_exact': n_enum, 'extreme_two_sided_n': int(two[i]), 'extreme_target_greater_n': int(right[i]),
         'target_control_pearson_r': stats.pearsonr(values[:,ta], values[:,co]).statistic,
         'signed_d_difference_sensitivity': directional[i], 'signed_p_two_sided': signed_two[i]/n_enum,
         'signed_p_target_greater': signed_right[i]/n_enum,
         'null_reference': 'shared group labels under patient exchangeability; both effects recomputed each allocation'}
        for i, (ta, co) in enumerate(combinations_to_test)
    ]


def pair_correlation(a, b):
    pearson = stats.pearsonr(a, b)
    ci = pearson.confidence_interval(.95)
    spearman = stats.spearmanr(a, b)
    rng = np.random.default_rng(SEED)
    sampled = rng.integers(0, len(a), size=(19999, len(a)))
    ra = stats.rankdata(a[sampled], axis=1)
    rb = stats.rankdata(b[sampled], axis=1)
    ra -= ra.mean(axis=1, keepdims=True)
    rb -= rb.mean(axis=1, keepdims=True)
    denom = np.sqrt(np.sum(ra*ra, axis=1)*np.sum(rb*rb, axis=1))
    keep = denom > 0
    rho_boot = np.sum(ra[keep]*rb[keep], axis=1)/denom[keep]
    low, high = np.quantile(rho_boot, [.025,.975])
    return {
        'pearson_r': pearson.statistic, 'pearson_ci95_low': ci.low, 'pearson_ci95_high': ci.high,
        'pearson_p_two_sided': pearson.pvalue, 'spearman_rho': spearman.statistic,
        'spearman_ci95_low': low, 'spearman_ci95_high': high, 'spearman_p_two_sided': spearman.pvalue,
        'pearson_ci_method': 'Fisher z', 'spearman_ci_method': 'paired patient percentile bootstrap',
        'spearman_p_method': 'two-sided asymptotic rank correlation test', 'valid_bootstrap_draws': int(keep.sum()),
    }


def host_analysis(matrix, groups, genes, axes, output):
    out, c3, coupling = [], [], []
    for name, ref, role in HOST_CONTRASTS:
        included = (groups == 'grade3') | np.isin(groups, ref)
        positive = groups[included] == 'grade3'
        values = effect_vectors(matrix.loc[genes, included].T, axes)
        for sym in values:
            a = values.loc[positive, sym].to_numpy()
            b = values.loc[~positive, sym].to_numpy()
            out.append({'cohort':'GSE32384', 'contrast':name, 'contrast_role':role,
                        'feature':sym, 'feature_class':feature_class(sym, axes), 'stat_unit':'patient',
                        'n_total':len(a)+len(b), 'n_grade3':len(a), 'n_reference':len(b),
                        'effect_input_scale':'log2 RMA expression' if sym in genes else 'mean of gene z within contrast',
                        **host_row(a,b)})
        if name != 'grade3_vs_untreated':
            c3.extend(exact_c3(score_columns(values), positive, name, role))
            coupling.append({'cohort':'GSE32384', 'sample_scope':'oxaliplatin_exposed' if len(positive)==19 else 'all_available',
                             'score_x':MAIN, 'score_y':HOMEOSTASIS, 'stat_unit':'patient', 'n_total':len(positive),
                             **pair_correlation(values[MAIN].to_numpy(), values[HOMEOSTASIS].to_numpy())})
    frame = pd.DataFrame(out)
    family_bh(frame, 'wilcoxon_rank_sum_p', ['contrast','feature_class'], 'wilcoxon_bh_within_family')
    emit(frame, output/'host_effect_sizes.tsv')
    emit(c3, output/'host_c3_joint_permutation.tsv')
    emit(coupling, output/'host_axis_coupling.tsv')


def categorical_codes(obs, key):
    obj = obs[key]
    labels = [item.decode() if isinstance(item, bytes) else str(item) for item in obj['categories'][:]]
    codes = obj['codes'][:].astype(int)
    assert codes.min() >= 0 and codes.max() < len(labels)
    return labels, codes


def paired_row(a, b):
    n = len(a)
    delta = a-b
    sd = delta.std(ddof=1)
    assert sd > 0
    hw = stats.t.ppf(.975, n-1)*sd/np.sqrt(n)
    paired = stats.ttest_rel(a,b)
    return {'mean_first':a.mean(), 'mean_second':b.mean(), 'paired_mean_difference':delta.mean(),
            'paired_mean_ci95_low':delta.mean()-hw, 'paired_mean_ci95_high':delta.mean()+hw,
            'paired_cohen_dz':delta.mean()/sd, 'paired_t':paired.statistic, 'paired_t_p':paired.pvalue}


def atlas_analysis(path, genes, axes, output, expected):
    with h5py.File(path, 'r') as atlas:
        variables = [item.decode() if isinstance(item, bytes) else str(item) for item in atlas['var/_index'][:]]
        assert len(set(variables)) == len(variables)
        positions = {item:i for i,item in enumerate(variables)}
        keep_pos = [positions[g] for g in genes]
        donors, donor = categorical_codes(atlas['obs'], 'donor_id')
        labels, label = categorical_codes(atlas['obs'], 'author_cell_type')
        health, _ = categorical_codes(atlas['obs'], 'condition')
        assert health == ['Healthy'] and LSEC|NON_LSEC|{'LSEC'} == set(labels)
        bed_for = np.array([0 if x in LSEC else 1 if x in NON_LSEC else 2 for x in labels])
        bed = bed_for[label]
        indices = donor * 2 + bed
        included = bed < 2
        n_cells, n_vars = (int(x) for x in atlas['X'].attrs['shape'])
        assert n_cells == expected['cells_n'] and len(np.unique(donor)) == expected['donor_id_n']
        assert n_vars == len(variables) and atlas['X'].attrs['encoding-type'] == 'csr_matrix'
        lib = np.zeros(len(donors)*2)
        sums = np.zeros((len(donors)*2, len(genes)))
        matrix = atlas['X']
        indptr = matrix['indptr'][:]
        # Nothing indexed by donor or cell is exported from this file.
        for start in range(0, n_cells, 4096):
            stop = min(start+4096, n_cells)
            ptr = indptr[start:stop+1]
            sl = slice(ptr[0], ptr[-1])
            raw_counts = matrix['data'][sl]
            assert np.all(np.isfinite(raw_counts) & (raw_counts >= 0) & (raw_counts == np.floor(raw_counts)))
            sparse = csr_matrix((raw_counts, matrix['indices'][sl], ptr-ptr[0]), shape=(stop-start,n_vars))
            use = included[start:stop]
            keys = indices[start:stop][use]
            np.add.at(lib, keys, np.asarray(sparse.sum(axis=1, dtype=float)).ravel()[use])
            np.add.at(sums, keys, sparse[:, keep_pos].toarray()[use])
    lib = lib.reshape(-1,2)
    sums = sums.reshape(-1,2,len(genes))
    pairs = np.all(lib>0, axis=1)
    n = int(pairs.sum())
    assert n == expected['paired_LSEC_vs_non_sinusoidal_donors_n'] == 96
    norm = np.log2(1+sums[pairs]/lib[pairs,:,None]*1e6)
    values = effect_vectors(pd.DataFrame(norm.reshape(n*2,len(genes)), columns=genes), axes)
    out = []
    for sym in values:
        a = values[sym].to_numpy()[0::2]
        b = values[sym].to_numpy()[1::2]
        difference = a - b
        signed_rank = stats.wilcoxon(difference, alternative='two-sided', zero_method='wilcox', method='approx')
        out.append({'cohort':'HLiCA_confirmed_EC', 'contrast':'LSEC_vs_non_sinusoidal_EC',
                    'feature':sym, 'feature_class':feature_class(sym, axes), 'stat_unit':'donor',
                    'donor_n':n, 'n_pairs':n, 'scope':'healthy paired donor-level pseudobulk',
                    'effect_input_scale':'log2(CPM+1)' if sym in genes else 'mean of gene z within paired donor beds',
                    **paired_row(a,b), 'wilcoxon_signed_rank_statistic':signed_rank.statistic,
                    'wilcoxon_signed_rank_p':signed_rank.pvalue,
                    'wilcoxon_method':'two-sided normal approximation with tie correction'})
    frame = pd.DataFrame(out)
    family_bh(frame, 'paired_t_p', ['feature_class'], 'paired_t_bh_within_family')
    family_bh(frame, 'wilcoxon_signed_rank_p', ['feature_class'], 'wilcoxon_bh_within_family')
    emit(frame, output/'hlica_paired_pseudobulk.tsv')
    return {'total_donors':int(len(np.unique(donor))), 'paired_donors':n, 'cell_n_qc':n_cells,
            'raw_integer_counts_verified':True, 'library_scope':'full assayed transcriptome',
            'pairing':'Periportal and Central Venous LSEC versus Hepatic Artery, Portal Vein, and Vascular Endothelial Cell; nonspecific LSEC omitted',
            'privacy':'Only summaries across all paired donors; no donor- or cell-indexed output.'}


def facs_analysis(matrix, groups, genes, axes, output):
    patients, sorts = groups
    values = effect_vectors(matrix.loc[genes].T,axes)
    first = values.loc[sorts=='CD31'].assign(block=patients[sorts=='CD31']).set_index('block').sort_index()
    second = values.loc[sorts!='CD31'].assign(block=patients[sorts!='CD31']).groupby('block').mean()
    assert first.index.equals(second.index) and len(first)==6
    sign_grid = np.asarray(list(product((-1,1), repeat=len(first))))
    out = []
    for sym in first:
        a, b = first[sym].to_numpy(), second[sym].to_numpy()
        delta = a-b
        statistic = abs(delta.mean())
        extreme = int(np.sum(np.abs((sign_grid@delta)/len(first)) >= statistic-1e-11))
        out.append({'cohort':'GSE39396', 'contrast':'CD31_vs_mean_EPCAM_CD45_FAP', 'feature':sym,
                    'feature_class':feature_class(sym, axes), 'stat_unit':'patient', 'patient_n':len(first),
                    'n_pairs':len(first), 'arrays_n_qc':matrix.shape[1],
                    'effect_input_scale':'log2 RMA expression' if sym in genes else 'mean of gene z within four sorts',
                    **paired_row(a,b), 'sign_flip_p_exact_two_sided':extreme/len(sign_grid),
                    'n_sign_assignments':len(sign_grid), 'extreme_sign_assignments_n':extreme,
                    'evidence_role':'prespecified supplemental compartment localization'})
    frame = pd.DataFrame(out)
    family_bh(frame, 'sign_flip_p_exact_two_sided', ['feature_class'], 'sign_flip_bh_within_family')
    emit(frame, output/'facs_paired_sign_flip.tsv')


def emit(rows, path):
    frame = rows if isinstance(rows,pd.DataFrame) else pd.DataFrame(rows)
    frame.to_csv(path, sep='\t', index=False, na_rep='NA', float_format='%.12g')


def main():
    panel = json.loads((PROJECT/'ENTITY_PANEL_LOCK.json').read_text())
    axis_genes = panel['axes']
    assert set(axis_genes) == set(AXIS_NAMES)
    axes = {name: declared.split() for name, declared in zip(AXIS_NAMES.values(),EXPECTED_POOLS)}
    for key,label in AXIS_NAMES.items():
        assert sorted(axes[label]) == sorted(axis_genes[key])
    genes = sum(axes.values(), [])
    assert len(genes)==len(set(genes))==20
    axes[NO_FLT1] = [gene for gene in axes[MAIN] if gene!='FLT1']
    assert not RESULTS.exists() and not PLOT_DATA.exists(), 'Read existing Gate 2 outputs before any retry'
    scout = json.loads((PROJECT/'metadata/stage1_scout_summary.json').read_text())
    selected_sources = {k:scout['inputs'][k] for k in ['GSE32384','GSE39396','HLiCA_confirmed_EC']}
    for items in selected_sources.values():
        for f in items:
            assert sha(f['path'])==f['sha256'], 'Input file SHA-256 hash mismatch'
    c1_scout = scout['C1_by_cohort_gene']
    probes = []
    host, h_group = read_array('GSE32384','GPL6244',genes,c1_scout['GSE32384'],probes)
    facs, f_group = read_array('GSE39396','GPL13158',genes,c1_scout['GSE39396'],probes)
    # Restrict private intermediates to a short-lived server temp directory.
    with tempfile.TemporaryDirectory(prefix='crc_sos_tx_') as scratch_name:
        scratch = Path(scratch_name)
        out = scratch/'aggregate'
        out.mkdir(mode=0o700)
        emit(probes, out/'array_probe_mapping.tsv')
        host_analysis(host,h_group,genes,axes,out)
        print('Host effects, patient permutations and coupling complete', flush=True)
        atlas_info = atlas_analysis(ATLAS,genes,axes,out,scout['cohorts']['HLiCA_confirmed_EC'])
        facs_analysis(facs,f_group,genes,axes,out)
        print('Atlas pseudobulk and FACS paired summaries complete', flush=True)
        host.to_csv(scratch/'host.tsv', sep='\t', index_label='gene')
        facs.to_csv(scratch/'facs.tsv', sep='\t', index_label='gene')
        emit(pd.DataFrame({'group':h_group}),scratch/'host_design.tsv')
        emit(pd.DataFrame({'block':f_group[0], 'sort':f_group[1]}),scratch/'facs_design.tsv')
        emit([{'axis':axis,'gene':gene} for axis,vals in axes.items() for gene in vals],scratch/'axes.tsv')
        rlog = out/'r_backend.log'
        with rlog.open('w') as log:
            run = subprocess.run(['Rscript','--vanilla',str(PROJECT/'scripts/limma_and_secact_inference.R'),str(scratch)],
                                 stdout=log,stderr=log,check=False)
        if run.returncode:
            # Salvage the already completed aggregate results, without retaining any observation-level data.
            RESULTS.parent.mkdir(exist_ok=True)
            # Exceptional checkpoint is deliberately not the final results directory.
            failed = RESULTS.parent / 'gate2_partial_backend'
            if not failed.exists():
                shutil.copytree(out, failed)
            raise RuntimeError(f'R backend failed ({run.returncode}). Read aggregate-only diagnostic in results/transcriptomics_host_atlas_partial_backend.')
        print('Native limma and SecAct backend complete', flush=True)
        manifest = {
            'project_id':PROJECT.name, 'gate':'Gate2', 'planned_step':'Step 1 only', 'inputs':selected_sources,
            'entity_panel_lock_sha256':sha(PROJECT/'ENTITY_PANEL_LOCK.json'),
            'host_denominators':{k:int(v) for k,v in Counter(h_group).items()},
            'atlas':atlas_info, 'FACS':{'patients':6,'sorts_per_patient':4,'arrays_qc':24},
            'qualified_genes':genes, 'locked_axes':{k:v for k,v in axes.items() if k!=NO_FLT1},
            'prespecified_sensitivity_no_flt1':axes[NO_FLT1], 'result_method_tags':{
                'C3_primary_effect':'absolute Cohen d magnitude difference. Two-sided exact shared-label P used for the C3 decision. Signed contrast reported as sensitivity.',
                'permutation_zero_leakage':'fixed Stage 1 informed primary axis, full 92378 and 1307504 allocations, no subset selection or score fitting; discovery only',
                'candidate_funnel':'NOT_RUN_OPTIONAL_FIXED_SCORE_PRIMARY',
                'HLiCA_inference':'paired donor means, cells used for expression aggregation only',
            },
            'analysis_code_files':{f:sha(PROJECT/'scripts'/f) for f in ('host_liver_and_atlas_transcriptomics.py','limma_and_secact_inference.R')},
            'downstream_source_files_opened':[], 'external_tumor_response_models_fit':0,
            'pharmacovigilance_drug_event_tables_fit':0, 'pharmacovigilance_regression_models_fit':0,
        }
        (out/'gate2_method_manifest.json').write_text(json.dumps(manifest,indent=2,allow_nan=False)+'\n')
        plot_sources = {
            'host_effect_sizes.tsv':'host_effect_sizes_plot_data.tsv',
            'host_c3_joint_permutation.tsv':'host_C3_plot_data.tsv',
            'host_axis_coupling.tsv':'host_axis_coupling_plot_data.tsv',
            'hlica_paired_pseudobulk.tsv':'HLiCA_compartment_plot_data.tsv',
            'facs_paired_sign_flip.tsv':'FACS_localization_plot_data.tsv',
            'host_secact_prespecified_ligands.tsv':'SecAct_ligand_plot_data.tsv',
        }
        plot_out = scratch/'plot_data'
        plot_out.mkdir()
        for source, dest in plot_sources.items():
            shutil.copyfile(out/source, plot_out/dest)
        RESULTS.parent.mkdir(exist_ok=True)
        PLOT_DATA.parent.mkdir(exist_ok=True)
        shutil.copytree(out, RESULTS)
        shutil.copytree(plot_out, PLOT_DATA)
        print('Gate 2 aggregate results and plot_data ready', flush=True)


if __name__ == '__main__':
    main()
