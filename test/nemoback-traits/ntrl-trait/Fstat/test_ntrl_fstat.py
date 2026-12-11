# -*- coding: utf-8 -*-
''' test_ntrl_fstat.py -- ntrl F-statistics: habitat_ntrl / patch_ntrl / metacommunity_ntrl (collectors + statistics)

    Run (pynemo -> conda env metaibm-nemo-test6):
        PYTHONDONTWRITEBYTECODE=1 ~/miniconda3/envs/metaibm-nemo-test6/bin/python -B test_ntrl_fstat.py [group ...]

    Groups:
        habitat     hab_ntrl_statistics: hand-calculated values, loop reference on random data, nan / ValueError contracts
        patch       patch_ntrl_statistics: hand-calculated values (raw, Nei & Chesser, WC84), loop references, degenerate data
        meta        meta_ntrl_statistics: hand-calculated raw hierarchy, Yang (1998) from quadratic forms, flat route == patch, degenerate groupings
        names       statistic names: docstring == dispatch, shape= comments == returned shapes, user manual names accepted
        invariance  order of individuals / habitats / patches, strand swap, allele relabelling, ntrl_all padding, locus subsets, duplicated individuals
        mc          Monte Carlo with known theta / f: exact expectations of the estimators, |z| < 4
        lifecycle   real MetaIBM life cycle (2 species, 4 pools): mixin wiring, collectors vs direct TTrait reads, host-bound calls, ranges

    Every group runs in its own child process (Nemo's RAND is process-global). A child prints one '@@ {json}' line per check:
    PASS | FAIL | NOTE (NOTE = behaviour recorded, not judged). metaibm/ is imported read-only; Nemo writes only into temporary directories.
    The harness (Checker, run_child, parent_report) and the reference implementations are shared with test_ntrl_fstat_equivalence.py.
'''
import sys
sys.dont_write_bytecode = True                  # never drop __pycache__ into metaibm/ or this folder
import os, re, json, time, random, shutil, hashlib, inspect, tempfile, subprocess, warnings, traceback, collections
from fractions import Fraction
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
PROJECT_ROOT = HERE.parents[3]
GROUPS = ('habitat', 'patch', 'meta', 'names', 'invariance', 'mc', 'lifecycle')
MANUAL = PROJECT_ROOT / 'examples' / 'ntrl-examples' / 'ntrl-Fstat' / 'USER-MANNUAL-ntrl-F-statistics.md'
SOURCES = ('metaibm/habitat_ntrl.py', 'metaibm/patch_ntrl.py', 'metaibm/metacommunity_ntrl.py', 'metaibm/habitat.py', 'metaibm/patch.py', 'metaibm/metacommunity.py')

HAB_STATS = ('freq_array', 'ho_array', 'ho', 'hs_array', 'hs', 'fis', 'hs_nei_array', 'hs_nei', 'fis_nei', 'allele_num_array', 'allnb', 'fixloc')
PATCH_STATS = ('freq_array', 'ho_array', 'ho', 'hs_array', 'hs', 'ht_array', 'ht', 'fis', 'fst', 'fit',
               'hs_nei_array', 'hs_nei', 'ht_nei_array', 'ht_nei', 'fis_nei', 'fst_nei', 'fit_nei',
               'ho_wc_array', 'ho_wc', 'hs_wc_array', 'hs_wc', 'ht_wc_array', 'ht_wc', 'fis_wc', 'fst_wc', 'fit_wc',
               'allele_num_array', 'allnb', 'hab_allele_num_array', 'allnbh', 'fixloc', 'fixloch')
META_HIER_STATS = ('hi', 'hh', 'hp', 'hm', 'f_ih', 'f_ip', 'f_im', 'f_hp', 'f_hm', 'f_pm',
                   'hi_yang', 'hh_yang', 'hp_yang', 'hm_yang', 'f_ih_yang', 'f_ip_yang', 'f_im_yang', 'f_hp_yang', 'f_hm_yang', 'f_pm_yang',
                   'patch_allele_num_array', 'allnbp', 'fixlocp')
PATCH_F = {'raw': ('fis', 'fst', 'fit'), 'nei': ('fis_nei', 'fst_nei', 'fit_nei'), 'wc': ('fis_wc', 'fst_wc', 'fit_wc')}

##****************************** child side: shared harness ******************************
def same(ours, ref, tol=1e-12):
    ''' equal shapes, nan at the same places, |ours - ref| <= tol * max(1, |ref|) elsewhere; RETURN: (ok, max |diff| or reason) '''
    ours_array, ref_array = np.asarray(ours, dtype=float), np.asarray(ref, dtype=float)
    if ours_array.shape != ref_array.shape: return False, 'shape %s vs %s' % (ours_array.shape, ref_array.shape)
    if (np.isnan(ours_array) != np.isnan(ref_array)).any(): return False, 'nan at different places'
    diff_array = np.abs(np.where(np.isnan(ref_array), 0, ours_array - ref_array))
    if np.isinf(ref_array).any() and (ours_array[np.isinf(ref_array)] != ref_array[np.isinf(ref_array)]).any(): return False, 'inf differs'
    diff_array = np.where(np.isinf(ref_array), 0, diff_array)
    ok = bool((diff_array <= tol * np.maximum(1, np.abs(np.nan_to_num(ref_array, posinf=0, neginf=0)))).all())
    return ok, float(diff_array.max()) if diff_array.size else 0.0

def short(value):
    ''' compact text of a value for a check detail '''
    value_array = np.asarray(value, dtype=float)
    if value_array.ndim == 0: return '%.10g' % value_array
    return '[%s%s]' % (', '.join('%.6g' % x for x in value_array.ravel()[:4]), ', ...' if value_array.size > 4 else '')

class Checker:
    ''' one child process: seeds, imports from root, check() / compare() reporting '''
    def __init__(self, group, root, seed):
        sys.path.insert(0, str(root))
        random.seed(seed)
        np.random.seed(seed)
        warnings.simplefilter('ignore')                                   # 0 / 0 -> nan is part of the contract; numpy warns on it
        from metaibm.habitat_ntrl import habitat_ntrl
        from metaibm.patch_ntrl import patch_ntrl
        from metaibm.metacommunity_ntrl import metacommunity_ntrl
        self.habitat_ntrl, self.patch_ntrl, self.metacommunity_ntrl = habitat_ntrl, patch_ntrl, metacommunity_ntrl
        self.hab_stat, self.patch_stat, self.meta_stat = habitat_ntrl.hab_ntrl_statistics, patch_ntrl.patch_ntrl_statistics, metacommunity_ntrl.meta_ntrl_statistics
        self.group, self.root, self.rng = group, Path(root), np.random.default_rng(seed)
        self.tallies = collections.OrderedDict()
        self.cache = tempfile.mkdtemp(prefix='ntrl_fstat_%s_' % group)

    def check(self, check_id, ok, detail='', note=False):
        status = 'NOTE' if note else ('PASS' if ok else 'FAIL')
        print('@@ ' + json.dumps({'group': self.group, 'id': check_id, 'status': status, 'detail': str(detail)}), flush=True)

    def compare(self, check_id, label, ours, ref, tol=1e-12):
        ''' one comparison counted under check_id; flush() prints one check per check_id '''
        ok, diff = same(ours, ref, tol)
        tally = self.tallies.setdefault(check_id, {'n': 0, 'max': 0.0, 'bad': []})
        tally['n'] += 1
        if ok: tally['max'] = max(tally['max'], diff)
        else: tally['bad'].append('%s: ours %s, reference %s (%s)' % (label, short(ours), short(ref), diff if isinstance(diff, str) else '%.1e' % diff))

    def flush(self):
        for check_id, tally in self.tallies.items():
            if tally['bad']: self.check(check_id, False, '%d / %d differ; %s' % (len(tally['bad']), tally['n'], ' ; '.join(tally['bad'][:3])))
            else: self.check(check_id, True, '%d comparisons, max |diff| %.1e' % (tally['n'], tally['max']))
        self.tallies.clear()

    def close(self):
        shutil.rmtree(self.cache, ignore_errors=True)

##****************************** data ******************************
def genotypes(rows):
    ''' rows: one list of (strand 0, strand 1) pairs per individual -> (n, L, 2) int array '''
    return np.array(rows, dtype=int).reshape(len(rows), -1, 2)

def draw_habitat(rng, freq_array, n, f):
    ''' n individuals from per-locus allele frequencies (L, K); copy 2 identical by descent with P = f; f < 0: copy 2 forced to another allele with P = -f '''
    loci_num, allele_num = freq_array.shape
    genotype_array = np.empty((n, loci_num, 2), dtype=int)
    for locus in range(loci_num):
        first_array = rng.choice(allele_num, size=n, p=freq_array[locus])
        second_array = rng.choice(allele_num, size=n, p=freq_array[locus])
        if f > 0: second_array = np.where(rng.random(n) < f, first_array, second_array)
        elif f < 0 and allele_num > 1: second_array = np.where(rng.random(n) < -f, (first_array + rng.integers(1, allele_num, size=n)) % allele_num, second_array)
        genotype_array[:, locus, 0], genotype_array[:, locus, 1] = first_array, second_array
    return genotype_array

def balding_nichols(rng, freq_array, theta):
    ''' per locus p ~ Dirichlet(freq * (1 - theta) / theta): E[p] = freq, Var(p_u) = theta freq_u (1 - freq_u); theta 0 -> freq itself '''
    if theta <= 0: return freq_array.copy()
    new_freq_array = np.array([rng.dirichlet(np.maximum(freq * (1 - theta) / theta, 1e-9)) for freq in freq_array])
    return new_freq_array / new_freq_array.sum(axis=1, keepdims=True)

def random_meta(rng, patch_num=None, max_habs=4, sizes=(1, 2, 3, 5, 8, 20, 40), loci_num=None, allele_num=None):
    ''' {patch: {hab: (n, L, 2)}}: patch and habitat Balding-Nichols frequencies, inbreeding f, sizes may be 1; RETURN: (meta dict, K) '''
    patch_num = patch_num or int(rng.integers(1, 5))
    loci_num = loci_num or int(rng.choice([1, 2, 5, 9]))
    allele_num = allele_num or int(rng.choice([2, 3, 5, 12]))
    base_freq_array = rng.dirichlet(np.ones(allele_num), size=loci_num)
    theta_patch, theta_hab, f = float(rng.choice([0, 0.05, 0.3])), float(rng.choice([0, 0.05, 0.3])), float(rng.choice([-0.5, 0, 0.2, 0.8]))
    meta = {}
    for patch_index in range(patch_num):
        patch_freq_array = balding_nichols(rng, base_freq_array, theta_patch)
        meta['patch%d' % patch_index] = {'h%d' % hab_index: draw_habitat(rng, balding_nichols(rng, patch_freq_array, theta_hab), int(rng.choice(sizes)), f)
                                         for hab_index in range(int(rng.integers(1, max_habs + 1)))}
    return meta, allele_num

def flat(meta):
    ''' {patch: {hab: arr}} -> {patch/hab: arr}: every habitat as one deme '''
    return {'%s/%s' % (patch_name, hab_name): genotype_array for patch_name, hab_dir in meta.items() for hab_name, genotype_array in hab_dir.items()}

##****************************** reference implementations (written from the papers, loops) ******************************
def ratio_f(numerator, denominator):
    ''' F = 1 - numerator / denominator with numpy semantics (0 / 0 -> nan) '''
    return 1 - np.float64(numerator) / np.float64(denominator)

def ref_hab(genotype_array, allele_num):
    ''' one habitat: counts of allele copies and heterozygotes, individual by individual -> every hab_ntrl_statistics value '''
    individual_num, loci_num, _ = genotype_array.shape
    count_array, het_array = np.zeros((loci_num, allele_num)), np.zeros(loci_num)
    for individual in range(individual_num):
        for locus in range(loci_num):
            first, second = int(genotype_array[individual, locus, 0]), int(genotype_array[individual, locus, 1])
            count_array[locus, first] += 1
            count_array[locus, second] += 1
            het_array[locus] += first != second
    freq_array, ho_array = count_array / (2 * individual_num), het_array / individual_num
    hs_array = np.array([1 - sum(p * p for p in row) for row in freq_array])
    hs_nei_array = np.float64(individual_num) / np.float64(individual_num - 1) * (hs_array - ho_array / (2 * individual_num))
    allele_num_array = np.array([np.count_nonzero(row) for row in count_array])
    return {'freq_array': freq_array, 'ho_array': ho_array, 'ho': ho_array.mean(), 'hs_array': hs_array, 'hs': hs_array.mean(),
            'fis': ratio_f(ho_array.mean(), hs_array.mean()), 'hs_nei_array': hs_nei_array, 'hs_nei': hs_nei_array.mean(),
            'fis_nei': ratio_f(ho_array.mean(), hs_nei_array.mean()), 'allele_num_array': allele_num_array, 'allnb': allele_num_array.mean(),
            'fixloc': int((allele_num_array == 1).sum())}

def ref_wc(hab_ls, allele_num):
    ''' Weir & Cockerham (1984) eq. 2-4 allele by allele, in the paper's form p_bar (1 - p_bar) - (r - 1) / r s2 -> (3, L) = c, b, a summed over alleles '''
    r, loci_num = len(hab_ls), hab_ls[0].shape[1]
    n_array = np.array([genotype_array.shape[0] for genotype_array in hab_ls], dtype=float)
    n_bar = n_array.sum() / r
    if r == 1 or n_bar == 1: return np.full((3, loci_num), np.nan)
    n_c = (r * n_bar - (n_array ** 2).sum() / (r * n_bar)) / (r - 1)
    component_array = np.zeros((3, loci_num))
    for locus in range(loci_num):
        for allele in range(allele_num):
            p_array = np.array([np.count_nonzero(g[:, locus, :] == allele) / (2 * g.shape[0]) for g in hab_ls])
            h_array = np.array([np.count_nonzero((g[:, locus, 0] == allele) != (g[:, locus, 1] == allele)) / g.shape[0] for g in hab_ls])
            p_bar = (n_array * p_array).sum() / (r * n_bar)
            s2 = (n_array * (p_array - p_bar) ** 2).sum() / ((r - 1) * n_bar)
            h_bar = (n_array * h_array).sum() / (r * n_bar)
            a = n_bar / n_c * (s2 - (p_bar * (1 - p_bar) - (r - 1) / r * s2 - h_bar / 4) / (n_bar - 1))
            b = n_bar / (n_bar - 1) * (p_bar * (1 - p_bar) - (r - 1) / r * s2 - (2 * n_bar - 1) / (4 * n_bar) * h_bar)
            component_array[:, locus] += (h_bar / 2, b, a)
    return component_array

def ref_patch(hab_ls, allele_num):
    ''' habitats as demes: Nei & Chesser (1983) as in hierfstat basic.stats (habitats equal, harmonic n), WC84, allele counts from sets '''
    hab_num, loci_num = len(hab_ls), hab_ls[0].shape[1]
    hab_ref_ls = [ref_hab(genotype_array, allele_num) for genotype_array in hab_ls]
    n_array = np.array([genotype_array.shape[0] for genotype_array in hab_ls], dtype=float)
    freq_array = np.mean([hab_ref['freq_array'] for hab_ref in hab_ref_ls], axis=0)
    ho_array = np.mean([hab_ref['ho_array'] for hab_ref in hab_ref_ls], axis=0)
    hs_array = np.mean([hab_ref['hs_array'] for hab_ref in hab_ref_ls], axis=0)
    ht_array = 1 - (freq_array ** 2).sum(axis=1)
    n_tilde = hab_num / (1 / n_array).sum()                                                           # harmonic mean of the habitat sizes
    msp2_array = np.mean([(hab_ref['freq_array'] ** 2).sum(axis=1) for hab_ref in hab_ref_ls], axis=0)  # hierfstat msp2: mean over pops of sum p^2
    hs_nei_array = n_tilde / np.float64(n_tilde - 1) * (1 - msp2_array - ho_array / (2 * n_tilde))
    ht_nei_array = 1 - (freq_array ** 2).sum(axis=1) + hs_nei_array / (n_tilde * hab_num) - ho_array / (2 * n_tilde * hab_num)
    c_array, b_array, a_array = ref_wc(hab_ls, allele_num)
    allele_sets = [[set(genotype_array[:, locus, :].ravel().tolist()) for locus in range(loci_num)] for genotype_array in hab_ls]
    allele_num_array = np.array([len(set().union(*[allele_sets[h][locus] for h in range(hab_num)])) for locus in range(loci_num)])
    hab_allele_num_array = np.array([[len(allele_sets[h][locus]) for locus in range(loci_num)] for h in range(hab_num)])
    ho, hs, ht, hs_nei, ht_nei = ho_array.mean(), hs_array.mean(), ht_array.mean(), hs_nei_array.mean(), ht_nei_array.mean()
    return {'freq_array': freq_array, 'ho_array': ho_array, 'ho': ho, 'hs_array': hs_array, 'hs': hs, 'ht_array': ht_array, 'ht': ht,
            'fis': ratio_f(ho, hs), 'fst': ratio_f(hs, ht), 'fit': ratio_f(ho, ht),
            'hs_nei_array': hs_nei_array, 'hs_nei': hs_nei, 'ht_nei_array': ht_nei_array, 'ht_nei': ht_nei,
            'fis_nei': ratio_f(ho, hs_nei), 'fst_nei': ratio_f(hs_nei, ht_nei), 'fit_nei': ratio_f(ho, ht_nei),
            'ho_wc_array': c_array, 'ho_wc': c_array.mean(), 'hs_wc_array': b_array + c_array, 'hs_wc': (b_array + c_array).mean(),
            'ht_wc_array': a_array + b_array + c_array, 'ht_wc': (a_array + b_array + c_array).mean(),
            'fis_wc': np.float64(b_array.mean()) / (b_array + c_array).mean(), 'fst_wc': np.float64(a_array.mean()) / (a_array + b_array + c_array).mean(),
            'fit_wc': ratio_f(c_array.mean(), (a_array + b_array + c_array).mean()),
            'allele_num_array': allele_num_array, 'allnb': allele_num_array.mean(), 'hab_allele_num_array': hab_allele_num_array,
            'allnbh': hab_allele_num_array.mean(), 'fixloc': int((allele_num_array == 1).sum()), 'fixloch': (hab_allele_num_array == 1).sum() / hab_num}

def ref_yang_sigma(meta, allele_num):
    ''' Yang (1998) nested ANOVA from quadratic forms (independent of the C / SS bookkeeping in the source):
        SS_Y = |A_Y y|^2, A_Y = (group-mean projection of level Y) - (of the level above); E[SS_Y] = sum_X sigma_X sum_{g in X} |A_Y 1_g|^2;
        solve K sigma = MS per allele -> (sigma_J, sigma_I, sigma_H, sigma_P) summed over alleles, averaged over loci '''
    hab_ls = [genotype_array for hab_dir in meta.values() for genotype_array in hab_dir.values()]
    patch_of_hab = [patch_index for patch_index, hab_dir in enumerate(meta.values()) for _ in hab_dir]
    ind_label, hab_label, patch_label = [], [], []
    individual = 0
    for hab_index, genotype_array in enumerate(hab_ls):
        for _ in range(genotype_array.shape[0]):
            ind_label += [individual, individual]
            hab_label += [hab_index, hab_index]
            patch_label += [patch_of_hab[hab_index]] * 2
            individual += 1
    copy_num = len(ind_label)
    label_ls = [np.arange(copy_num), np.array(ind_label), np.array(hab_label), np.array(patch_label), np.zeros(copy_num, dtype=int)]  # copy, individual, habitat, patch, total
    def project(vector, label): return (np.bincount(label, weights=vector) / np.bincount(label))[label]
    def a_y(vector, level): return project(vector, label_ls[level]) - project(vector, label_ls[level + 1])
    df_array = np.array([len(np.unique(label_ls[level])) - len(np.unique(label_ls[level + 1])) for level in range(4)], dtype=float)
    if (df_array == 0).any(): return np.full(4, np.nan)
    k_matrix = np.zeros((4, 4))
    for level_y in range(4):
        for level_x in range(4):
            k_matrix[level_y, level_x] = sum(np.sum(a_y((label_ls[level_x] == group).astype(float), level_y) ** 2) for group in np.unique(label_ls[level_x])) / df_array[level_y]
    loci_num = hab_ls[0].shape[1]
    sigma_array = np.zeros((loci_num, 4))
    for locus in range(loci_num):
        copy_array = np.concatenate([genotype_array[:, locus, :].ravel() for genotype_array in hab_ls])   # individual by individual, strand 0 then 1
        for allele in range(allele_num):
            y = (copy_array == allele).astype(float)
            ms_array = np.array([np.sum(a_y(y, level) ** 2) for level in range(4)]) / df_array
            sigma_array[locus] += np.linalg.solve(k_matrix, ms_array)
    return sigma_array.mean(axis=0)

def ref_meta(meta, allele_num):
    ''' hierarchy: raw = within patch then over patches (loops over patches); Yang from ref_yang_sigma; patch allele counts from sets '''
    patch_ref_ls = [ref_patch(list(hab_dir.values()), allele_num) for hab_dir in meta.values()]
    hi, hh, hp = (np.mean([patch_ref[key] for patch_ref in patch_ref_ls]) for key in ('ho', 'hs', 'ht'))
    meta_freq_array = np.mean([patch_ref['freq_array'] for patch_ref in patch_ref_ls], axis=0)
    hm = (1 - (meta_freq_array ** 2).sum(axis=1)).mean()
    sigma_j, sigma_i, sigma_h, sigma_p = ref_yang_sigma(meta, allele_num)
    loci_num = next(iter(next(iter(meta.values())).values())).shape[1]
    patch_allele_num_array = np.array([[len(set(np.concatenate([g[:, locus, :].ravel() for g in hab_dir.values()]).tolist())) for locus in range(loci_num)] for hab_dir in meta.values()])
    total = sigma_j + sigma_i + sigma_h + sigma_p
    return {'hi': hi, 'hh': hh, 'hp': hp, 'hm': hm, 'f_ih': ratio_f(hi, hh), 'f_ip': ratio_f(hi, hp), 'f_im': ratio_f(hi, hm),
            'f_hp': ratio_f(hh, hp), 'f_hm': ratio_f(hh, hm), 'f_pm': ratio_f(hp, hm),
            'hi_yang': sigma_j, 'hh_yang': sigma_j + sigma_i, 'hp_yang': sigma_j + sigma_i + sigma_h, 'hm_yang': total,
            'f_ih_yang': sigma_i / (sigma_j + sigma_i), 'f_ip_yang': (sigma_i + sigma_h) / (sigma_j + sigma_i + sigma_h), 'f_im_yang': (sigma_i + sigma_h + sigma_p) / total,
            'f_hp_yang': sigma_h / (sigma_j + sigma_i + sigma_h), 'f_hm_yang': (sigma_h + sigma_p) / total, 'f_pm_yang': sigma_p / total,
            'patch_allele_num_array': patch_allele_num_array, 'allnbp': patch_allele_num_array.mean(), 'fixlocp': (patch_allele_num_array == 1).sum(axis=1).mean()}

def data_class(hab_ls):
    ''' degenerate data where some statistics are 0 / 0: 'one habitat', 'every habitat n = 1', 'monomorphic', 'every habitat fixed'; else 'regular' '''
    loci_num = hab_ls[0].shape[1]
    if len(hab_ls) == 1: return 'one habitat'
    if all(g.shape[0] == 1 for g in hab_ls): return 'every habitat n = 1'
    if all(len(set(np.concatenate([g[:, locus, :].ravel() for g in hab_ls]).tolist())) == 1 for locus in range(loci_num)): return 'monomorphic'
    if all(len(set(g[:, locus, :].ravel().tolist())) == 1 for g in hab_ls for locus in range(loci_num)): return 'every habitat fixed'
    return 'regular'

##****************************** hand-calculated toys ******************************
#   habitat A (n 4, K 3): locus 0 = (0,0) (0,1) (1,2) (2,2) -> p = 3/8, 1/4, 3/8, ho 1/2, hs 1 - 22/64 = 21/32, hs_nei 4/3 (21/32 - 1/16) = 19/24
#                         locus 1 = (1,1) x 4           -> p = 0, 1, 0, ho 0, hs 0, hs_nei 0
TOY_A = genotypes([[(0, 0), (1, 1)], [(0, 1), (1, 1)], [(1, 2), (1, 1)], [(2, 2), (1, 1)]])
TOY_A_VALUES = {'freq_array': [[Fraction(3, 8), Fraction(1, 4), Fraction(3, 8)], [0, 1, 0]], 'ho_array': [Fraction(1, 2), 0], 'ho': Fraction(1, 4),
                'hs_array': [Fraction(21, 32), 0], 'hs': Fraction(21, 64), 'fis': Fraction(5, 21), 'hs_nei_array': [Fraction(19, 24), 0],
                'hs_nei': Fraction(19, 48), 'fis_nei': Fraction(7, 19), 'allele_num_array': [3, 1], 'allnb': 2, 'fixloc': 1}
#   habitat B (n 2): locus 0 = (2,2) (2,1) -> p = 0, 1/4, 3/4, ho 1/2, hs 3/8;  locus 1 = (1,0) (0,0) -> p = 3/4, 1/4, 0, ho 1/2, hs 3/8
TOY_B = genotypes([[(2, 2), (1, 0)], [(2, 1), (0, 0)]])
#   patch {A, B}: freq = mean of A and B; ho_array 1/2, 1/4; hs_array 33/64, 3/16; ht_array 75/128, 15/32; harmonic n 8/3
TOY_PATCH_VALUES = {'freq_array': [[Fraction(3, 16), Fraction(1, 4), Fraction(9, 16)], [Fraction(3, 8), Fraction(5, 8), 0]],
                    'ho_array': [Fraction(1, 2), Fraction(1, 4)], 'ho': Fraction(3, 8), 'hs_array': [Fraction(33, 64), Fraction(3, 16)], 'hs': Fraction(45, 128),
                    'ht_array': [Fraction(75, 128), Fraction(15, 32)], 'ht': Fraction(135, 256),
                    'fis': Fraction(-1, 15), 'fst': Fraction(1, 3), 'fit': Fraction(13, 45),
                    'hs_nei_array': [Fraction(27, 40), Fraction(9, 40)], 'hs_nei': Fraction(9, 20),
                    'ht_nei_array': [Fraction(213, 320), Fraction(39, 80)], 'ht_nei': Fraction(369, 640),
                    'fis_nei': Fraction(1, 6), 'fst_nei': Fraction(9, 41), 'fit_nei': Fraction(43, 123),
                    'allele_num_array': [3, 2], 'allnb': Fraction(5, 2), 'hab_allele_num_array': [[3, 1], [2, 2]], 'allnbh': 2, 'fixloc': 0, 'fixloch': Fraction(1, 2)}
#   WC toy (K 2, L 1): habitat C = (0,0) (0,1), habitat D = (1,1) (1,1); n_bar = n_c = 2, r = 2
#   allele 0: p = 3/4, 0; p_bar 3/8; s2 9/32; h_bar 1/4; p_bar(1-p_bar) - s2/2 = 3/32 -> a 1/4, b 0, c 1/8; allele 1 the same -> a 1/2, b 0, c 1/4
TOY_WC = {'C': genotypes([[(0, 0)], [(0, 1)]]), 'D': genotypes([[(1, 1)], [(1, 1)]])}
TOY_WC_VALUES = {'ho_wc_array': [Fraction(1, 4)], 'ho_wc': Fraction(1, 4), 'hs_wc_array': [Fraction(1, 4)], 'hs_wc': Fraction(1, 4),
                 'ht_wc_array': [Fraction(3, 4)], 'ht_wc': Fraction(3, 4), 'fis_wc': 0, 'fst_wc': Fraction(2, 3), 'fit_wc': Fraction(2, 3)}
#   metacommunity {patch1: {A, B}, patch2: {E}}, E (n 2) = locus 0 (0,0) (0,1) -> ho 1/2, hs 3/8; locus 1 (2,2) (2,2) -> 0
#   hi = (3/8 + 1/4) / 2; hh = (45/128 + 3/16) / 2; hp = (135/256 + 3/16) / 2; hm from patch-mean frequencies = (327/512 + 79/128) / 2
TOY_E = genotypes([[(0, 0), (2, 2)], [(0, 1), (2, 2)]])
TOY_META_VALUES = {'hi': Fraction(5, 16), 'hh': Fraction(69, 256), 'hp': Fraction(183, 512), 'hm': Fraction(643, 1024),
                   'f_ih': Fraction(-11, 69), 'f_ip': Fraction(23, 183), 'f_im': Fraction(323, 643), 'f_hp': Fraction(15, 61), 'f_hm': Fraction(367, 643),
                   'f_pm': Fraction(277, 643), 'patch_allele_num_array': [[3, 2], [2, 1]], 'allnbp': 2, 'fixlocp': Fraction(1, 2)}

def as_float(value):
    return np.array(value, dtype=object).astype(float) if isinstance(value, list) else float(value)

##****************************** groups ******************************
def group_habitat(c):
    ''' hab_ntrl_statistics '''
    for statistic, expected in TOY_A_VALUES.items():
        c.compare('H1 hand-calculated habitat (n 4, K 3, L 2): every statistic', statistic, c.hab_stat(TOY_A, 3, statistic), as_float(expected), tol=1e-15)
    c.flush()

    for dataset in range(60):                                                              # random habitats, sizes 1-60, K 2-30, L 1-12, f -0.5..0.8
        allele_num, loci_num, size = int(c.rng.choice([2, 3, 7, 30])), int(c.rng.choice([1, 3, 12])), int(c.rng.choice([1, 2, 3, 10, 60]))
        genotype_array = draw_habitat(c.rng, c.rng.dirichlet(np.ones(allele_num) * 0.8, size=loci_num), size, float(c.rng.choice([-0.5, 0, 0.3, 0.8])))
        ref = ref_hab(genotype_array, allele_num)
        for statistic in HAB_STATS:
            c.compare('H2 60 random habitats vs loop reference: every statistic', '%d:%s' % (dataset, statistic), c.hab_stat(genotype_array, allele_num, statistic), ref[statistic])
    c.flush()

    nan_ok = all(np.isnan(c.hab_stat(None, 3, statistic)) for statistic in HAB_STATS + ('no_such_statistic',))
    c.check('H3 genotype_array None (species absent): every statistic nan, also an unknown name', nan_ok)
    try:
        c.hab_stat(TOY_A, 3, 'Ho')
        c.check('H4 unknown statistic -> ValueError naming it', False, 'no error')
    except ValueError as error: c.check('H4 unknown statistic -> ValueError naming it', 'Ho' in str(error), repr(error))

    single = {genotype_name: c.hab_stat(genotypes([pair_ls]), 4, statistic) for genotype_name, pair_ls in (('het', [(0, 1), (2, 3)]), ('hom', [(1, 1), (2, 2)])) for statistic in ('hs_nei', 'fis_nei')}
    single_other = [c.hab_stat(genotypes([[(0, 1), (2, 2)]]), 4, statistic) for statistic in ('ho', 'hs', 'fis', 'allnb', 'fixloc')]
    c.check('H5 n = 1: hs_nei and fis_nei nan (n - 1 = 0), raw values finite', all(np.isnan(v) for v in single.values()) and np.isfinite(single_other).all(),
            'n = 1 (0,1)(2,2): ho %.3g hs %.3g fis %.3g allnb %g fixloc %g' % tuple(single_other))

    mono = [c.hab_stat(np.zeros((5, 3, 2), dtype=int), 4, statistic) for statistic in ('ho', 'hs', 'hs_nei', 'fis', 'fis_nei', 'allnb', 'fixloc')]
    c.check('H6 every locus fixed: ho = hs = hs_nei = 0, fis and fis_nei nan, allnb 1, fixloc = L', mono[:3] == [0, 0, 0] and np.isnan(mono[3:5]).all() and mono[5:] == [1, 3],
            'ho hs hs_nei fis fis_nei allnb fixloc = %s' % ' '.join('%g' % v for v in mono))
    try:
        c.hab_stat(genotypes([[(0, 3)], [(1, 1)]]), 3, 'freq_array')
        c.check('H7 allele index >= ntrl_all -> ValueError (no silent spill into the next locus)', False, 'no error')
    except ValueError as error: c.check('H7 allele index >= ntrl_all -> ValueError (no silent spill into the next locus)', True, repr(error)[:100])

def group_patch(c):
    ''' patch_ntrl_statistics '''
    toy = {'A': TOY_A, 'B': TOY_B}
    for statistic, expected in TOY_PATCH_VALUES.items():
        c.compare('P1 hand-calculated patch {A (n 4), B (n 2)}: raw, Nei & Chesser, allele counts', statistic, c.patch_stat(toy, 3, statistic), as_float(expected), tol=1e-15)
    for statistic, expected in TOY_WC_VALUES.items():
        c.compare('P2 hand-calculated WC84 {C, D} (K 2, n 2 + 2): a 1/2, b 0, c 1/4', statistic, c.patch_stat(TOY_WC, 2, statistic), as_float(expected), tol=1e-15)
    c.flush()

    for dataset in range(80):                                                              # random patches: 2-6 habitats, sizes 1-40 incl. n = 1
        meta, allele_num = random_meta(c.rng, patch_num=1, max_habs=6)
        hab_ls = list(meta['patch0'].values())
        if len(hab_ls) == 1: hab_ls.append(draw_habitat(c.rng, c.rng.dirichlet(np.ones(allele_num), size=hab_ls[0].shape[1]), 7, 0.0))
        hab_dir = {'h%d' % index: genotype_array for index, genotype_array in enumerate(hab_ls)}
        ref = ref_patch(hab_ls, allele_num)
        for statistic in PATCH_STATS:
            tol = 1e-10 if statistic.endswith('_wc') or statistic.endswith('_wc_array') else 1e-12          # WC: the paper's form cancels ~1e-16
            c.compare('P3 80 random patches vs loop references (Nei & Chesser, WC84 paper form, sets): every statistic', '%d:%s' % (dataset, statistic),
                      c.patch_stat(hab_dir, allele_num, statistic), ref[statistic], tol)
        for kind, (fis, fst, fit) in PATCH_F.items():
            ours = [c.patch_stat(hab_dir, allele_num, statistic) for statistic in (fis, fst, fit)]
            if np.isfinite(ours).all(): c.compare('P4 1 - fit = (1 - fis)(1 - fst) for raw, nei, wc', '%d:%s' % (dataset, kind), 1 - ours[2], (1 - ours[0]) * (1 - ours[1]))
        hs, ht = c.patch_stat(hab_dir, allele_num, 'hs_array'), c.patch_stat(hab_dir, allele_num, 'ht_array')
        c.compare('P5 ht_array - hs_array = sum over alleles of the variance of habitat frequencies', str(dataset), ht - hs,
                  np.var([ref_hab(g, allele_num)['freq_array'] for g in hab_ls], axis=0).sum(axis=1))
    c.flush()

    nan_ok = all(np.isnan(c.patch_stat({}, 3, statistic)) for statistic in PATCH_STATS + ('no_such_statistic',))
    c.check('P6 empty dict (species absent): every statistic nan', nan_ok)
    try:
        c.patch_stat(toy, 3, 'fst_WC')
        c.check('P7 unknown statistic -> ValueError naming it', False, 'no error')
    except ValueError as error: c.check('P7 unknown statistic -> ValueError naming it', 'fst_WC' in str(error), repr(error))

    for statistic in ('freq_array', 'ho_array', 'ho', 'hs_array', 'hs', 'hs_nei_array', 'hs_nei', 'allele_num_array', 'allnb', 'fixloc'):
        c.compare('P8 one habitat: patch value == habitat value', statistic, c.patch_stat({'A': TOY_A}, 3, statistic), c.hab_stat(TOY_A, 3, statistic))
    c.flush()
    one = {statistic: c.patch_stat({'A': TOY_A}, 3, statistic) for statistic in PATCH_STATS}
    wc_nan = all(np.isnan(one[statistic]).all() for statistic in PATCH_STATS if '_wc' in statistic)
    c.check('P9 one habitat: ht = hs, fst = 0, fixloch = fixloc, allnbh = allnb; every _wc value nan (r - 1 = 0)',
            one['ht'] == one['hs'] and one['fst'] == 0 and one['fixloch'] == one['fixloc'] and one['allnbh'] == one['allnb'] and wc_nan,
            'ht %.6g hs %.6g fst %g fst_nei %.4g fis_wc %s' % (one['ht'], one['hs'], one['fst'], one['fst_nei'], one['fis_wc']))

    all_single = {'h%d' % h: genotypes([[(h % 3, (h + 1) % 3), (0, h % 2)]]) for h in range(5)}
    single = {statistic: c.patch_stat(all_single, 3, statistic) for statistic in PATCH_STATS}
    nei_wc = [statistic for statistic in PATCH_STATS if statistic.endswith(('_nei', '_nei_array', '_wc', '_wc_array'))]
    c.check('P10 every habitat n = 1: every _nei and _wc value nan (n - 1 = 0), raw values finite',
            all(np.isnan(single[statistic]).all() for statistic in nei_wc) and all(np.isfinite(single[statistic]).all() for statistic in PATCH_STATS if statistic not in nei_wc),
            'raw fst %.4g, fis %.4g' % (single['fst'], single['fis']))

    f_names = [name for names in PATCH_F.values() for name in names]
    mono_bad, fixed_bad, vector_num = [], [], 0
    for _ in range(300):                                                                   # random unequal sizes: float round-off must not turn 0 / 0 into a number
        sizes = c.rng.integers(1, 60, size=int(c.rng.integers(2, 9)))
        if (sizes == 1).all(): continue
        vector_num += 1
        mono = {'h%d' % h: np.full((size, 3, 2), 1, dtype=int) for h, size in enumerate(sizes)}
        mono_value = {statistic: c.patch_stat(mono, 4, statistic) for statistic in f_names + ['ho', 'hs', 'ht', 'fixloc', 'fixloch']}
        if not (all(np.isnan(mono_value[s]) for s in f_names) and mono_value['ho'] == mono_value['hs'] == mono_value['ht'] == 0 and mono_value['fixloc'] == mono_value['fixloch'] == 3):
            mono_bad.append('sizes %s: %s' % (sizes.tolist(), {s: round(float(mono_value[s]), 6) for s in f_names if not np.isnan(mono_value[s])}))
        fixed = {'h%d' % h: np.full((size, 3, 2), h, dtype=int) for h, size in enumerate(sizes)}
        fixed_value = {statistic: c.patch_stat(fixed, 9, statistic) for statistic in f_names}
        if not (all(fixed_value[s] == 1 for s in ('fst', 'fst_nei', 'fst_wc', 'fit', 'fit_nei', 'fit_wc')) and all(np.isnan(fixed_value[s]) for s in ('fis', 'fis_nei', 'fis_wc'))):
            fixed_bad.append('sizes %s: %s' % (sizes.tolist(), {s: float(fixed_value[s]) for s in f_names}))
    c.check('P11 monomorphic (one allele everywhere), %d random unequal size vectors: every F nan (0 / 0); ho = hs = ht = 0; fixloc = fixloch = L' % vector_num,
            not mono_bad, '; '.join(mono_bad[:2]) or 'all as expected')
    c.check('P12 every habitat fixed for its own allele, same size vectors: fst = fst_nei = fst_wc = 1, fit = fit_nei = fit_wc = 1, fis / fis_nei / fis_wc nan (0 / 0)',
            not fixed_bad, '%d differ; %s' % (len(fixed_bad), '; '.join(fixed_bad[:2])) if fixed_bad else 'all as expected')

    equal = {'h%d' % h: draw_habitat(c.rng, c.rng.dirichlet(np.ones(4), size=3), 12, 0.1) for h in range(5)}
    n_h_array = np.array([12] * 5)
    n_bar = c.patch_ntrl._patch_ntrl_wc_average_sample_size_n_bar(n_h_array)
    c.check('P13 WC helpers: equal sizes -> n_c = n_bar = n', n_bar == 12 and abs(c.patch_ntrl._patch_ntrl_wc_effective_sample_size_n_c(n_h_array, n_bar) - 12) < 1e-12)
    for statistic in ('hs_wc', 'ht_wc', 'fst_wc', 'fis_wc'):
        c.compare('P14 equal sizes: WC == its paper form', statistic, c.patch_stat(equal, 4, statistic), ref_patch(list(equal.values()), 4)[statistic], tol=1e-10)
    c.compare('P15 ho_wc == observed heterozygosity of all individuals pooled', 'random', c.patch_stat(equal, 4, 'ho_wc'),
              np.mean([g[:, :, 0] != g[:, :, 1] for g in equal.values()]))
    c.flush()

def group_meta(c):
    ''' meta_ntrl_statistics '''
    toy = {'patch1': {'A': TOY_A, 'B': TOY_B}, 'patch2': {'E': TOY_E}}
    for statistic, expected in TOY_META_VALUES.items():
        c.compare('M1 hand-calculated raw hierarchy {patch1: {A, B}, patch2: {E}}', statistic, c.meta_stat(toy, 3, statistic), as_float(expected), tol=1e-15)
    c.flush()

    regular = degenerate = 0
    for dataset in range(50):                                                              # 2-4 patches, 1-4 habitats each, sizes 1-40
        meta, allele_num = random_meta(c.rng, patch_num=int(c.rng.integers(2, 5)), sizes=(1, 2, 3, 5, 8, 20))
        hab_num = sum(len(hab_dir) for hab_dir in meta.values())
        if hab_num == len(meta): degenerate += 1
        else: regular += 1
        ref = ref_meta(meta, allele_num)
        for statistic in META_HIER_STATS:
            check_id = 'M2 50 random metacommunities, hierarchy vs references (raw loops, Yang from quadratic forms, sets)' if hab_num > len(meta) else 'M3 every patch one habitat (H = P): hierarchy vs references, Yang nan'
            c.compare(check_id, '%d:%s' % (dataset, statistic), c.meta_stat(meta, allele_num, statistic), ref[statistic], tol=1e-9)
        for statistic in PATCH_STATS:
            c.compare('M4 non-hierarchy statistic == patch_ntrl_statistics of all habitats as demes', '%d:%s' % (dataset, statistic),
                      c.meta_stat(meta, allele_num, statistic), c.patch_stat(flat(meta), allele_num, statistic), tol=0)
        hier = {statistic: c.meta_stat(meta, allele_num, statistic) for statistic in META_HIER_STATS}
        for suffix in ('', '_yang'):
            f = {key: hier[key + suffix] for key in ('f_ih', 'f_ip', 'f_im', 'f_hp', 'f_hm', 'f_pm')}
            if not np.isfinite(list(f.values())).all(): continue
            c.compare('M5 hierarchy products: (1-f_ih)(1-f_hp) = 1-f_ip, (1-f_hp)(1-f_pm) = 1-f_hm, (1-f_ih)(1-f_hp)(1-f_pm) = 1-f_im', '%d%s' % (dataset, suffix),
                      [1 - f['f_ip'], 1 - f['f_hm'], 1 - f['f_im']],
                      [(1 - f['f_ih']) * (1 - f['f_hp']), (1 - f['f_hp']) * (1 - f['f_pm']), (1 - f['f_ih']) * (1 - f['f_hp']) * (1 - f['f_pm'])], tol=1e-12)
        if hab_num > len(meta):
            c.compare('M6 hi_yang == ho_wc == observed heterozygosity of all individuals pooled', str(dataset), [hier['hi_yang'], c.meta_stat(meta, allele_num, 'ho_wc')],
                      [np.mean(np.concatenate([(g[:, :, 0] != g[:, :, 1]).ravel() for g in flat(meta).values()]))] * 2, tol=1e-12)
    c.flush()
    c.check('M7 random metacommunities used', True, 'H > P: %d, H = P: %d' % (regular, degenerate), note=True)

    meta, allele_num = random_meta(c.rng, patch_num=1, max_habs=4, sizes=(10, 20))
    while len(meta['patch0']) < 2: meta, allele_num = random_meta(c.rng, patch_num=1, max_habs=4, sizes=(10, 20))
    one_patch = {statistic: c.meta_stat(meta, allele_num, statistic) for statistic in META_HIER_STATS}
    c.check('M8 one patch (P - 1 = 0): every _yang value nan; raw hp = hm so f_pm = 0, f_hp = f_hm',
            all(np.isnan(one_patch[s]) for s in META_HIER_STATS if s.endswith('_yang')) and one_patch['f_pm'] == 0 and abs(one_patch['f_hp'] - one_patch['f_hm']) < 1e-15,
            'f_pm %g, f_hp %.6g, f_hm %.6g' % (one_patch['f_pm'], one_patch['f_hp'], one_patch['f_hm']))
    nan_ok = all(np.isnan(c.meta_stat({}, 3, statistic)) for statistic in META_HIER_STATS + PATCH_STATS + ('no_such_statistic',))
    c.check('M9 empty dict (species absent): every statistic nan', nan_ok)
    try:
        c.meta_stat(toy, 3, 'f_st')
        c.check('M10 unknown statistic -> ValueError naming it (raised by the patch route)', False, 'no error')
    except ValueError as error: c.check('M10 unknown statistic -> ValueError naming it (raised by the patch route)', 'f_st' in str(error), repr(error))

def group_names(c):
    ''' statistic names: docstring, dispatch, shape= comments, user manual '''
    def dispatch(func): return re.findall(r"statistic == '(\w+)'", inspect.getsource(func))
    def documented(text): return re.findall(r"'(\w+)'", text)
    hab_dispatch, patch_dispatch, meta_dispatch = dispatch(c.hab_stat), dispatch(c.patch_stat), dispatch(c.meta_stat)
    c.check('N1 dispatch names == the names this test covers (no duplicates)',
            hab_dispatch == list(HAB_STATS) and patch_dispatch == list(PATCH_STATS) and meta_dispatch == list(META_HIER_STATS),
            'habitat %d, patch %d, meta hierarchy %d' % (len(hab_dispatch), len(patch_dispatch), len(meta_dispatch)))
    meta_doc = c.meta_stat.__doc__
    hier_doc, flat_doc = meta_doc.split('Non-Hierarchy:')
    doc_ok = {'habitat': sorted(documented(c.hab_stat.__doc__)) == sorted(hab_dispatch), 'patch': sorted(documented(c.patch_stat.__doc__)) == sorted(patch_dispatch),
              'meta hierarchy': sorted(documented(hier_doc)) == sorted(meta_dispatch), 'meta non-hierarchy': sorted(documented(flat_doc)) == sorted(patch_dispatch)}
    c.check('N2 docstring names == dispatch names (habitat, patch, meta hierarchy, meta non-hierarchy == patch)', all(doc_ok.values()), doc_ok)

    meta, allele_num = random_meta(c.rng, patch_num=3, max_habs=3, sizes=(5, 8), loci_num=4)
    while sum(len(hab_dir) for hab_dir in meta.values()) <= 3: meta, allele_num = random_meta(c.rng, patch_num=3, max_habs=3, sizes=(5, 8), loci_num=4)
    hab_dir = flat(meta)
    symbol = {'L': 4, 'ntrl_all': allele_num, 'H': len(hab_dir), 'P': len(meta)}
    calls = {'habitat': (c.hab_stat, next(iter(hab_dir.values()))), 'patch': (c.patch_stat, hab_dir), 'meta': (c.meta_stat, meta)}
    shape_bad, shape_n = [], 0
    for level, (func, data) in calls.items():
        for line in inspect.getsource(func).splitlines():
            match = re.search(r"statistic == '(\w+)':.*#.*shape=\(([^)]*)\)", line)
            if not match: continue
            expected = tuple(symbol[token.strip()] for token in match.group(2).split(',') if token.strip())
            shape_n += 1
            if np.shape(func(data, allele_num, match.group(1))) != expected: shape_bad.append('%s %s: %s vs comment %s' % (level, match.group(1), np.shape(func(data, allele_num, match.group(1))), expected))
    c.check('N3 every "shape=(...)" in the dispatch comments == the returned shape', not shape_bad and shape_n == len(HAB_STATS) + len(PATCH_STATS) + len(META_HIER_STATS),
            '%d comments checked; %s' % (shape_n, '; '.join(shape_bad[:4]) or 'all equal'))

    if not MANUAL.exists():
        c.check('N4 user manual statistic names accepted by their method', False, 'manual not found: %s' % MANUAL.relative_to(PROJECT_ROOT), note=True)
        return
    text = MANUAL.read_text(encoding='utf-8')
    rows = {'hab_ntrl_statistics': c.hab_stat, 'patch_ntrl_statistics': c.patch_stat, 'meta_ntrl_statistics` - Three': c.meta_stat, 'meta_ntrl_statistics` - Two': c.meta_stat}
    manual_bad, manual_n = [], 0
    for line in text.split('## 2.')[0].splitlines():
        for key, func in rows.items():
            if not line.startswith('| `' + key): continue
            for name in re.findall(r'`(\w+)`', line.split('|', 2)[2]):
                manual_n += 1
                data = calls['habitat'][1] if func is c.hab_stat else (hab_dir if func is c.patch_stat else meta)
                try: func(data, allele_num, name)
                except ValueError: manual_bad.append('%s: %s' % (key.split('`')[0], name))
    c.check('N4 every statistic name in the user manual table (section 1) is accepted by its method', not manual_bad and manual_n > 0,
            '%d names; %s' % (manual_n, ', '.join(manual_bad) or 'all accepted'))

def group_invariance(c):
    ''' transformations of the data that must not change the statistics '''
    scalar_patch = [s for s in PATCH_STATS if not s.endswith('_array')]
    scalar_meta = [s for s in META_HIER_STATS if not s.endswith('_array')]
    def scalars(meta, allele_num): return [c.meta_stat(meta, allele_num, s) for s in scalar_meta] + [c.meta_stat(meta, allele_num, s) for s in scalar_patch]
    for dataset in range(25):
        meta, allele_num = random_meta(c.rng, patch_num=int(c.rng.integers(2, 4)), sizes=(2, 3, 5, 8, 20))
        base = scalars(meta, allele_num)
        label = str(dataset)

        shuffled = {p: {h: g[c.rng.permutation(g.shape[0])] for h, g in hab_dir.items()} for p, hab_dir in meta.items()}
        c.compare('I1 individuals shuffled within habitats', label, scalars(shuffled, allele_num), base, tol=1e-12)
        reordered = {p: {h: meta[p][h] for h in reversed(list(meta[p]))} for p in reversed(list(meta))}
        c.compare('I2 habitats and patches in reverse dict order', label, scalars(reordered, allele_num), base, tol=1e-12)
        c.compare('I2 habitats and patches in reverse dict order', label + ':hab_allele_num_array',
                  c.meta_stat(reordered, allele_num, 'hab_allele_num_array'), c.meta_stat(meta, allele_num, 'hab_allele_num_array')[::-1])
        c.compare('I2 habitats and patches in reverse dict order', label + ':patch_allele_num_array',
                  c.meta_stat(reordered, allele_num, 'patch_allele_num_array'), c.meta_stat(meta, allele_num, 'patch_allele_num_array')[::-1])
        swapped = {p: {h: g[:, :, ::-1].copy() for h, g in hab_dir.items()} for p, hab_dir in meta.items()}
        c.compare('I3 strands swapped (paternal <-> maternal)', label, scalars(swapped, allele_num), base, tol=1e-12)
        relabel = c.rng.permutation(allele_num)
        relabelled = {p: {h: relabel[g] for h, g in hab_dir.items()} for p, hab_dir in meta.items()}
        c.compare('I4 allele labels permuted: scalars unchanged', label, scalars(relabelled, allele_num), base, tol=1e-12)
        c.compare('I4 allele labels permuted: freq_array columns permuted', label, c.meta_stat(relabelled, allele_num, 'freq_array')[:, relabel], c.meta_stat(meta, allele_num, 'freq_array'), tol=1e-15)
        c.compare('I5 ntrl_all + 3 (unused allele states): scalars unchanged', label, scalars(meta, allele_num + 3), base, tol=1e-12)
        padded = c.meta_stat(meta, allele_num + 3, 'freq_array')
        c.compare('I5 ntrl_all + 3: freq_array gets 3 zero columns', label, padded, np.hstack([c.meta_stat(meta, allele_num, 'freq_array'), np.zeros((padded.shape[0], 3))]), tol=0)

        loci_num = next(iter(flat(meta).values())).shape[1]
        subset = c.rng.permutation(loci_num)[:max(1, loci_num // 2 + 1)]
        sub_meta = {p: {h: g[:, subset, :] for h, g in hab_dir.items()} for p, hab_dir in meta.items()}
        for statistic in [s for s in PATCH_STATS if s.endswith('_array')]:
            whole = c.meta_stat(meta, allele_num, statistic)
            c.compare('I6 locus subset and order: each-locus arrays follow the loci', label + ':' + statistic, c.meta_stat(sub_meta, allele_num, statistic),
                      whole[:, subset] if statistic == 'hab_allele_num_array' else whole[subset], tol=1e-12)
        c.compare('I6 locus subset and order: each-locus arrays follow the loci', label + ':patch_allele_num_array', c.meta_stat(sub_meta, allele_num, 'patch_allele_num_array'),
                  c.meta_stat(meta, allele_num, 'patch_allele_num_array')[:, subset])

        doubled = {p: {h: np.concatenate([g, g]) for h, g in hab_dir.items()} for p, hab_dir in meta.items()}
        raw = ['freq_array', 'ho', 'hs', 'ht', 'fis', 'fst', 'fit', 'allnb', 'allnbh', 'fixloc', 'fixloch', 'hi', 'hh', 'hp', 'hm', 'f_ih', 'f_ip', 'f_im', 'f_hp', 'f_hm', 'f_pm', 'allnbp', 'fixlocp']
        c.compare('I7 every individual duplicated (same frequencies): raw statistics and allele counts unchanged', label,
                  np.concatenate([np.ravel(c.meta_stat(doubled, allele_num, s)) for s in raw]), np.concatenate([np.ravel(c.meta_stat(meta, allele_num, s)) for s in raw]), tol=1e-12)
    c.flush()

def mc_meta(rng, base_freq_array, theta_patch, theta_hab, f, patch_hab_sizes):
    ''' nested Balding-Nichols metacommunity: patch_hab_sizes = [[n per habitat] per patch] '''
    meta = {}
    for patch_index, sizes in enumerate(patch_hab_sizes):
        patch_freq_array = balding_nichols(rng, base_freq_array, theta_patch)
        meta['p%d' % patch_index] = {'h%d' % hab_index: draw_habitat(rng, balding_nichols(rng, patch_freq_array, theta_hab), size, f) for hab_index, size in enumerate(sizes)}
    return meta

def group_mc(c):
    ''' Monte Carlo: statistics minus their exact expectation, mean over replicates, |z| < 4 (z = mean / standard error) '''
    def z_test(check_id, diff_ls, detail_prefix=''):
        diff_array = np.array(diff_ls)
        z_value = diff_array.mean() / (diff_array.std(ddof=1) / np.sqrt(len(diff_array)))
        c.check(check_id, abs(z_value) < 4, '%sbias %+.5f, z %+.2f (%d replicates)' % (detail_prefix, diff_array.mean(), z_value, len(diff_array)))

    allele_num, loci_num, replicate_num = 4, 40, 150
    settings = (('theta 0.1, f 0.2, 8 habitats n 15', 0.1, 0.2, [15] * 8), ('theta 0, f 0, 5 habitats n 4', 0.0, 0.0, [4] * 5), ('theta 0.3, f 0.6, 12 habitats n 6', 0.3, 0.6, [6] * 12))
    for name, theta, f, sizes in settings:
        diff = collections.defaultdict(list)
        for _ in range(replicate_num):
            base_freq_array = c.rng.dirichlet(np.ones(allele_num) * 2, size=loci_num)
            he0 = (1 - (base_freq_array ** 2).sum(axis=1)).mean()
            hab_dir = mc_meta(c.rng, base_freq_array, 0.0, theta, f, [sizes])['p0']
            value = {s: c.patch_stat(hab_dir, allele_num, s) for s in ('ho', 'hs', 'ht', 'hs_nei', 'ht_nei', 'ho_wc', 'hs_wc', 'ht_wc')}
            n, hab_num = sizes[0], len(sizes)
            diff['ho'].append(value['ho'] - (1 - f) * (1 - theta) * he0)
            diff['hs'].append(value['hs'] - (1 - theta) * he0 * (1 - (1 + f) / (2 * n)))
            diff['ht'].append(value['ht'] - (he0 * (1 - theta / hab_num) - (1 - theta) * he0 * (1 + f) / (2 * n * hab_num)))
            diff['ho_wc'].append(value['ho_wc'] - (1 - f) * (1 - theta) * he0)
            diff['hs_nei'].append(value['hs_nei'] - (1 - theta) * he0)
            diff['ht_nei'].append(value['ht_nei'] - he0 * (1 - theta / hab_num))
            diff['hs_wc'].append(value['hs_wc'] - (1 - theta) * he0)
            diff['ht_wc'].append(value['ht_wc'] - he0)
        z_test('MC1 %s: E[ho] = (1 - f)(1 - theta) He0' % name, diff['ho'])
        z_test('MC1 %s: E[ho_wc] = (1 - f)(1 - theta) He0' % name, diff['ho_wc'])
        z_test('MC2 %s: raw E[hs] = (1 - theta) He0 (1 - (1 + f) / 2n)  (sampling bias of the raw value)' % name, diff['hs'])
        z_test('MC2 %s: raw E[ht] = He0 (1 - theta / H) - (1 - theta) He0 (1 + f) / (2nH)' % name, diff['ht'])
        z_test('MC3 %s: Nei & Chesser E[hs_nei] = (1 - theta) He0' % name, diff['hs_nei'])
        z_test('MC3 %s: Nei & Chesser E[ht_nei] = He0 (1 - theta / H)' % name, diff['ht_nei'])
        z_test('MC4 %s: WC84 E[hs_wc] = E[b + c] = (1 - theta) He0' % name, diff['hs_wc'])
        z_test('MC4 %s: WC84 E[ht_wc] = E[a + b + c] = He0' % name, diff['ht_wc'])

    ratio = collections.defaultdict(list)                                                  # F ratios: unequal sizes, many loci (ratio bias O(1 / L))
    sizes = [3, 30, 8, 15, 5, 40, 12, 20]
    for _ in range(100):
        base_freq_array = c.rng.dirichlet(np.ones(allele_num) * 2, size=100)
        hab_dir = mc_meta(c.rng, base_freq_array, 0.0, 0.1, 0.2, [sizes])['p0']
        for s in ('fst_wc', 'fis_wc', 'fit_wc', 'fst', 'fst_nei'): ratio[s].append(c.patch_stat(hab_dir, allele_num, s))
    z_test('MC5 unequal sizes 3-40, theta 0.1, f 0.2: WC84 fst_wc estimates theta', np.array(ratio['fst_wc']) - 0.1)
    z_test('MC5 unequal sizes 3-40, theta 0.1, f 0.2: WC84 fis_wc estimates f', np.array(ratio['fis_wc']) - 0.2)
    z_test('MC5 unequal sizes 3-40, theta 0.1, f 0.2: WC84 fit_wc estimates 1 - (1 - theta)(1 - f)', np.array(ratio['fit_wc']) - 0.28)
    c.check('MC6 same data: raw fst above theta (sampling inflates it), fst_nei near theta (H - 1) / (H - theta) for fixed habitats', True,
            'mean fst %.4f, fst_nei %.4f, fst_wc %.4f; theta 0.1, theta (H - 1) / (H - theta) = %.4f' % (np.mean(ratio['fst']), np.mean(ratio['fst_nei']), np.mean(ratio['fst_wc']), 0.1 * 7 / 7.9), note=True)

    nested = collections.defaultdict(list)                                                  # Yang: patches -> habitats -> individuals, unequal design
    theta_patch, theta_hab, f = 0.15, 0.1, 0.2
    design = [[10, 4, 25], [8, 8], [3, 12, 6, 20], [15], [5, 9, 30], [7, 7, 7], [12, 2], [20, 6, 10]]
    for _ in range(100):
        base_freq_array = c.rng.dirichlet(np.ones(allele_num) * 2, size=80)
        he0 = (1 - (base_freq_array ** 2).sum(axis=1)).mean()
        meta = mc_meta(c.rng, base_freq_array, theta_patch, theta_hab, f, design)
        value = {s: c.meta_stat(meta, allele_num, s) for s in ('hi_yang', 'hh_yang', 'hp_yang', 'hm_yang', 'f_ih_yang', 'f_hp_yang', 'f_pm_yang', 'f_hm_yang', 'f_im_yang', 'f_pm', 'f_hp')}
        nested['hm_yang'].append(value['hm_yang'] - he0)
        nested['hp_yang'].append(value['hp_yang'] - (1 - theta_patch) * he0)
        nested['hh_yang'].append(value['hh_yang'] - (1 - theta_patch) * (1 - theta_hab) * he0)
        nested['hi_yang'].append(value['hi_yang'] - (1 - theta_patch) * (1 - theta_hab) * (1 - f) * he0)
        for s in ('f_ih_yang', 'f_hp_yang', 'f_pm_yang', 'f_hm_yang', 'f_im_yang', 'f_pm', 'f_hp'): nested[s].append(value[s])
    for s, expected in (('hm_yang', 'He0'), ('hp_yang', '(1 - theta_P) He0'), ('hh_yang', '(1 - theta_P)(1 - theta_H) He0'), ('hi_yang', '(1 - theta_P)(1 - theta_H)(1 - f) He0')):
        z_test('MC7 Yang, 8 patches x 1-4 habitats x n 2-30, theta_P 0.15, theta_H 0.1, f 0.2: E[%s] = %s' % (s, expected), nested[s])
    for s, target in (('f_pm_yang', theta_patch), ('f_hp_yang', theta_hab), ('f_ih_yang', f), ('f_hm_yang', 1 - (1 - theta_patch) * (1 - theta_hab)), ('f_im_yang', 1 - (1 - theta_patch) * (1 - theta_hab) * (1 - f))):
        z_test('MC8 Yang, same design: %s estimates %.4f' % (s, target), np.array(nested[s]) - target)
    c.check('MC9 same data: raw f_pm, f_hp vs theta_P 0.15, theta_H 0.1', True, 'mean f_pm %.4f, f_hp %.4f (sampling inflates raw F)' % (np.mean(nested['f_pm']), np.mean(nested['f_hp'])), note=True)

    unequal = []
    for _ in range(300):
        base_freq_array = c.rng.dirichlet(np.ones(allele_num) * 2, size=40)
        he0 = (1 - (base_freq_array ** 2).sum(axis=1)).mean()
        unequal.append(c.patch_stat(mc_meta(c.rng, base_freq_array, 0.0, 0.1, 0.3, [[3, 3, 60]])['p0'], allele_num, 'hs_nei') - 0.9 * he0)
    c.check('MC10 unequal sizes 3 / 3 / 60, theta 0.1, f 0.3: hs_nei - (1 - theta) He0 (harmonic-n approximation of Nei & Chesser)', True,
            'bias %+.4f +- %.4f' % (np.mean(unequal), np.std(unequal, ddof=1) / np.sqrt(len(unequal))), note=True)

##****************************** lifecycle (pynemo) ******************************
def lifecycle_species(c, species_id, allele_num, loci_num, seed):
    from pynemo.params import SimParameters
    from metaibm.indfactory import indfactory
    params = SimParameters()
    rows = (('replicates', 1), ('generations', 1), ('patch_number', 1), ('patch_capacity', 1), ('aging', 1), ('run_mode', 'silent'),
            ('root_dir', c.cache), ('logfile', c.cache + '/nemo.log'), ('filename', species_id),
            ('quanti_traits', 2), ('quanti_loci', 40), ('quanti_mutation_rate', 0.0), ('quanti_environmental_variance', '{{0.0, 0.0}}'),
            ('quanti_allele_model', 'continuous'), ('quanti_init_model', 2), ('quanti_init_value', '{{0.5, 0.5}}'), ('quanti_init_variance', '{{0.002, 0.002}}'),
            ('quanti_mutation_variance', 0.01), ('ntrl_loci', loci_num), ('ntrl_all', allele_num), ('ntrl_mutation_rate', 0.01), ('ntrl_mutation_model', 1), ('ntrl_init_model', 1))
    for key, value in rows: params.add(key, value)
    return indfactory(species_id, ['phenotype-1', 'phenotype-2'], params, trait_keys=('quant', 'ntrl'), seed=seed)

def group_lifecycle(c):
    ''' real MetaIBM objects: mixin wiring, collectors vs direct TTrait reads, host-bound calls '''
    from pynemo import _nemo
    import metaibm
    from metaibm.habitat_ntrl import habitat_ntrl
    from metaibm.patch_ntrl import patch_ntrl
    from metaibm.metacommunity_ntrl import metacommunity_ntrl
    from metaibm.metacommunity_global_habitat_network import metacommunity_global_habitat_network
    _nemo.cvar.SILENT_RUN = True

    mro = {'habitat': [k.__name__ for k in metaibm.habitat.__mro__], 'patch': [k.__name__ for k in metaibm.patch.__mro__], 'metacommunity': [k.__name__ for k in metaibm.metacommunity.__mro__]}
    c.check('W1 host classes: habitat(habitat_ntrl), patch(patch_ntrl), metacommunity(metacommunity_ntrl, metacommunity_global_habitat_network)',
            metaibm.habitat.__mro__[1:] == (habitat_ntrl, object) and metaibm.patch.__mro__[1:] == (patch_ntrl, object)
            and metaibm.metacommunity.__mro__[1:] == (metacommunity_ntrl, metacommunity_global_habitat_network, object), mro)
    clash = []
    for host, mixin in ((metaibm.habitat, habitat_ntrl), (metaibm.patch, patch_ntrl), (metaibm.metacommunity, metacommunity_ntrl)):
        for name in [n for n in vars(mixin) if not n.startswith('__')]:
            clash += ['%s.%s also in %s' % (mixin.__name__, name, other.__name__) for other in host.__mro__ if other not in (mixin, object) and name in vars(other)]
    c.check('W2 no mixin method name is defined anywhere else in its host MRO (nothing shadowed)', not clash, '; '.join(clash) or 'no clash')
    stateless = all('__init__' not in vars(mixin) and all(callable(v) or isinstance(v, staticmethod) for n, v in vars(mixin).items() if not n.startswith('__'))
                    for mixin in (habitat_ntrl, patch_ntrl, metacommunity_ntrl))
    c.check('W3 mixins are stateless: no __init__, only methods / static methods', stateless)

    species = {'sp1': lifecycle_species(c, 'sp1', 6, 8, 11), 'sp2': lifecycle_species(c, 'sp2', 2, 5, 12)}
    allele_num = {sid: int(factory.nemo_params_dict['ntrl_all']) for sid, factory in species.items()}
    loci_num = {sid: int(factory.nemo_params_dict['ntrl_loci']) for sid, factory in species.items()}
    meta = metaibm.metacommunity(metacommunity_name='m')
    layout = {'patch0': [(5, 5), (3, 4), (2, 2)], 'patch1': [(4, 4), (1, 1)], 'patch2': [(6, 6)]}
    global_index = 0
    for patch_index, (patch_name, hab_shape_ls) in enumerate(layout.items()):
        patch_obj = metaibm.patch(patch_name=patch_name, patch_index=patch_index, location=(0, patch_index))
        for hab_index, (length, width) in enumerate(hab_shape_ls):
            patch_obj.add_habitat(hab_name='h%d' % hab_index, hab_index=hab_index, hab_location=(0, hab_index), num_env_types=2, env_types_name=('env1', 'env2'),
                                  mean_env_ls=[0.5, 0.5], var_env_ls=[0.025 ** 2, 0.025 ** 2], length=length, width=width, dormancy_pool_max_size=6, global_index=global_index)
            global_index += 1
        meta.add_patch(patch_name=patch_name, patch_object=patch_obj)
    for patch_name, patch_obj in meta.set.items():                                         # sp2 only in patch1, mixed with sp1
        for hab_obj in patch_obj.set.values():
            for row in range(hab_obj.length):
                for col in range(hab_obj.width):
                    factory = species['sp2'] if (patch_name == 'patch1' and (row + col) % 3 == 0) else species['sp1']
                    hab_obj.add_individual(factory.make_founder(np.random.choice(('male', 'female')), home_habitat=hab_obj.global_index), row, col)

    def scan(hab_obj, species_id, pool_name):
        ''' independent read: walk the microsite grid / the pools, read the ntrl TTrait of each individual allele by allele '''
        out = []
        for name in pool_name:
            if name == 'microsite_individuals': indi_ls = [x for row in hab_obj.set['microsite_individuals'] for x in row if x is not None and x.species_id == species_id]
            else: indi_ls = [x for x in getattr(hab_obj, name) if x.species_id == species_id]
            for indi in indi_ls:
                trait = indi.nemo_indi_obj.getTrait(indi.indfactory.traits_index['ntrl'])
                out.append(np.array([[trait.get_allele(locus, 0), trait.get_allele(locus, 1)] for locus in range(loci_num[species_id])], dtype=int))
        return out

    def digest():
        ''' ids at every microsite and in every pool + minted / recycled counters '''
        parts = []
        for patch_obj in meta.set.values():
            for hab_obj in patch_obj.set.values():
                parts.append([x.nemo_indi_obj.getID() if x is not None else -1 for row in hab_obj.set['microsite_individuals'] for x in row])
                parts += [[x.nemo_indi_obj.getID() for x in getattr(hab_obj, pool)] for pool in ('offspring_pool', 'immigrant_pool', 'dormancy_pool')]
        parts.append([(f.minted_num, f.recycled_num) for f in species.values()])
        return hashlib.md5(json.dumps(parts).encode()).hexdigest()

    pool_sets = (('microsite_individuals',), ('offspring_pool',), ('immigrant_pool',), ('dormancy_pool',), ('microsite_individuals', 'offspring_pool', 'immigrant_pool', 'dormancy_pool'))
    pool_individuals = collections.Counter()
    bound_names = ('fst_nei', 'fis_wc', 'f_pm', 'hm_yang', 'allnbp', 'freq_array')
    def collect_and_check(step, before):
        for pool_name in pool_sets:
            pool_label = '+'.join(p.split('_')[0] for p in pool_name)
            for species_id in species:
                meta_dir = meta.get_meta_ntrl_genotype_arrays(species_id, pool_name)
                for patch_name, patch_obj in meta.set.items():
                    patch_dir = patch_obj.get_patch_ntrl_genotype_arrays(species_id, pool_name)
                    for hab_name, hab_obj in patch_obj.set.items():
                        ref_ls = scan(hab_obj, species_id, pool_name)
                        array = hab_obj.get_hab_ntrl_genotype_array(species_id, pool_name)
                        pool_individuals[pool_label] += len(ref_ls)
                        label = 't%d %s %s %s/%s' % (step, pool_label, species_id, patch_name, hab_name)
                        same_individuals = (array is None and not ref_ls) or (array is not None and array.shape[0] == len(ref_ls) and sorted(x.tobytes() for x in array) == sorted(x.tobytes() for x in ref_ls))
                        c.compare('C1 habitat collector == direct TTrait get_allele(locus, strand) reads of the same individuals (every step, pool, species, habitat)', label, float(same_individuals), 1.0)
                        shape_ok = (array is None) if not ref_ls else (array is not None and array.dtype.kind == 'i' and array.shape[1:] == (loci_num[species_id], 2) and array.min() >= 0 and array.max() < allele_num[species_id])
                        c.compare('C2 None when the habitat holds no individual of the species; else int array (n, ntrl_loci, 2) with alleles in [0, ntrl_all)', label, float(shape_ok), 1.0)
                        c.compare('C3 patch dict: habitat key present iff it holds the species; value == habitat collector', label,
                                  float((hab_name in patch_dir) == bool(ref_ls) and (hab_name not in patch_dir or np.array_equal(patch_dir[hab_name], array))), 1.0)
                    c.compare('C4 metacommunity dict: patch key present iff its dict is non-empty; value == patch collector', '%s %s' % (label, patch_name),
                              float((patch_name in meta_dir) == bool(patch_dir) and (not patch_dir or (list(meta_dir[patch_name]) == list(patch_dir) and all(np.array_equal(meta_dir[patch_name][h], patch_dir[h]) for h in patch_dir)))), 1.0)
                if not meta_dir: continue
                for statistic in bound_names:
                    c.compare('C5 host-bound calls == mixin class calls (metacommunity, patch, habitat)', '%s %s' % (label, statistic),
                              meta.meta_ntrl_statistics(meta_dir, allele_num[species_id], statistic), metacommunity_ntrl.meta_ntrl_statistics(meta_dir, allele_num[species_id], statistic), tol=0)
                first_patch = next(iter(meta_dir)); first_hab = next(iter(meta_dir[first_patch]))
                c.compare('C5 host-bound calls == mixin class calls (metacommunity, patch, habitat)', label + ' patch hs_nei_array',
                          meta.set[first_patch].patch_ntrl_statistics(meta_dir[first_patch], allele_num[species_id], 'hs_nei_array'), patch_ntrl.patch_ntrl_statistics(meta_dir[first_patch], allele_num[species_id], 'hs_nei_array'), tol=0)
                c.compare('C5 host-bound calls == mixin class calls (metacommunity, patch, habitat)', label + ' habitat freq_array',
                          meta.set[first_patch].set[first_hab].hab_ntrl_statistics(meta_dir[first_patch][first_hab], allele_num[species_id], 'freq_array'), habitat_ntrl.hab_ntrl_statistics(meta_dir[first_patch][first_hab], allele_num[species_id], 'freq_array'), tol=0)
                value = {s: meta.meta_ntrl_statistics(meta_dir, allele_num[species_id], s) for s in ('ho', 'hs', 'ht', 'hi', 'hh', 'hp', 'hm', 'allnb', 'allnbh', 'allnbp', 'fixloc', 'fixloch', 'fixlocp', 'hab_allele_num_array', 'patch_allele_num_array')}
                patch_row = np.repeat(np.arange(len(meta_dir)), [len(hab_dir) for hab_dir in meta_dir.values()])          # patch of each habitat row
                ordered = (0 <= value['ho'] <= 1 and 0 <= value['hs'] <= value['ht'] + 1e-15 <= 1 + 1e-15 and value['hh'] <= value['hp'] + 1e-15 <= value['hm'] + 2e-15
                           and value['allnbh'] <= value['allnb'] and value['allnbp'] <= value['allnb'] <= allele_num[species_id] and value['fixloc'] <= min(value['fixloch'], value['fixlocp'])
                           and (value['patch_allele_num_array'][patch_row] >= value['hab_allele_num_array']).all())
                c.compare('C6 real data ranges: 0 <= ho <= 1, hs <= ht <= 1, hh <= hp <= hm; allnbh, allnbp <= allnb <= K; fixloc <= fixloch, fixlocp; patch allele number >= each of its habitats',
                          't%d %s %s' % (step, pool_label, species_id), float(ordered), 1.0)
            if len(pool_name) > 1:
                for species_id in species:
                    for patch_obj in meta.set.values():
                        for hab_obj in patch_obj.set.values():
                            joined = hab_obj.get_hab_ntrl_genotype_array(species_id, pool_name)
                            parts = [a for a in (hab_obj.get_hab_ntrl_genotype_array(species_id, (p,)) for p in pool_name) if a is not None]
                            c.compare('C7 several pools == the single pools concatenated in pool_name order', 't%d %s' % (step, species_id),
                                      float((joined is None and not parts) or (joined is not None and np.array_equal(joined, np.concatenate(parts)))), 1.0)
        c.compare('C8 collecting changes nothing (ids at microsites and in pools, minted / recycled)', 't%d' % step, float(digest() == before), 1.0)

    raised = ''
    for step in range(10):
        meta.meta_dead_selection(0.1, 0.5, method='niche_gaussian')
        meta.meta_sex_reproduce_mutate_into_offspring_pool(1)
        meta.meta_dispersal_within_patch_from_offspring_to_immigrant_pool(0.3)
        before = digest()
        try: collect_and_check(step, before)
        except Exception as error:                                                         # report, then stop the life cycle
            raised = 't%d: %s' % (step, ''.join(traceback.format_exception(error)[-3:]).replace('\n', ' ')[-500:])
            break
        meta.meta_local_germinate_from_offspring_immigrant_and_dormancy_pool(is_remove=True)
        meta.meta_dormancy_process_from_offspring_pool_and_immigrant_pool()
        meta.meta_clear_up_offspring_and_immigrant_pool()
    c.flush()
    c.check('C0 no exception while collecting and computing in the life cycle', not raised, raised or '10 steps')
    absent = (meta.get_meta_ntrl_genotype_arrays('sp9'), meta.set['patch0'].get_patch_ntrl_genotype_arrays('sp9'), meta.set['patch0'].set['h0'].get_hab_ntrl_genotype_array('sp9'))
    c.check('C9 absent species: {} / {} / None, and the statistics of them nan', absent == ({}, {}, None) and np.isnan(meta.meta_ntrl_statistics(absent[0], 6, 'fst_wc'))
            and np.isnan(meta.set['patch0'].patch_ntrl_statistics(absent[1], 6, 'fst_wc')) and np.isnan(meta.set['patch0'].set['h0'].hab_ntrl_statistics(absent[2], 6, 'hs')))
    c.check('C10 individuals read per pool over 10 steps (all species, all habitats)', min(pool_individuals.values()) > 0, dict(pool_individuals), note=True)
    meta.meta_clear_up_microsite_individuals(); meta.meta_clear_up_offspring_and_immigrant_pool(); meta.meta_clear_up_dormancy_pool()
    c.check('C11 bookkeeping after clearing everything: minted == recycled for both species', all(f.minted_num == f.recycled_num for f in species.values()),
            {sid: (f.minted_num, f.recycled_num) for sid, f in species.items()})

GROUP_FUNCS = {'habitat': (group_habitat, 1), 'patch': (group_patch, 2), 'meta': (group_meta, 3), 'names': (group_names, 4),
               'invariance': (group_invariance, 5), 'mc': (group_mc, 6), 'lifecycle': (group_lifecycle, 7)}

##****************************** parent side: shared runner ******************************
def run_child(script, args, timeout=3600):
    ''' run `script --child ...args` in a fresh process; RETURN: (checks, raw output, exit code, seconds) '''
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE='1')
    t0 = time.time()
    try:
        result = subprocess.run([sys.executable, '-I', '-B', str(script), '--child'] + [str(a) for a in args], capture_output=True, text=True, env=env, cwd=tempfile.gettempdir(), timeout=timeout)
        raw, code = result.stdout + result.stderr, result.returncode
    except subprocess.TimeoutExpired as error:
        raw, code = (error.stdout.decode() if isinstance(error.stdout, bytes) else (error.stdout or '')), 'timeout %ds' % timeout
    checks = [json.loads(line[3:]) for line in raw.splitlines() if line.startswith('@@ ')]
    return checks, raw, code, time.time() - t0

def md5(path): return hashlib.md5(Path(path).read_bytes()).hexdigest()

def print_header():
    import pynemo
    so_name = [f for f in os.listdir(os.path.dirname(pynemo.__file__)) if f.startswith('_nemo')][0]
    head = subprocess.run(['git', '-C', str(PROJECT_ROOT), 'rev-parse', '--short', 'HEAD'], capture_output=True, text=True).stdout.strip()
    print('python %s | numpy %s | pynemo %s md5 %s | HEAD %s' % (sys.version.split()[0], np.__version__, so_name, md5(Path(pynemo.__file__).parent / so_name), head))
    for rel in SOURCES: print('  %-34s md5 %s' % (rel, md5(PROJECT_ROOT / rel)))

def add_child(results, group, checks, code, raw):
    results.extend(checks)
    if code != 0: results.append({'group': group, 'id': '%s/child-exit' % group, 'status': 'FAIL', 'detail': 'exit %s: %s' % (code, raw[-800:].replace('\n', ' '))})

def parent_report(results, t_all):
    ''' print the markdown table; RETURN: exit code (1 on any FAIL) '''
    counts = {s: sum(1 for x in results if x['status'] == s) for s in ('PASS', 'FAIL', 'NOTE')}
    print('\n| status | group | check | detail |\n|---|---|---|---|')
    for x in results: print('| %s | %s | %s | %s |' % (x['status'], x['group'], x['id'], x['detail'].replace('|', '\\|')))
    print('\nPASS %d  FAIL %d  NOTE %d  (%.0fs)' % (counts['PASS'], counts['FAIL'], counts['NOTE'], time.time() - t_all))
    return 1 if counts['FAIL'] else 0

def main(groups):
    print_header()
    results, t_all = [], time.time()
    for group in groups:
        checks, raw, code, seconds = run_child(Path(__file__).resolve(), [group, PROJECT_ROOT])
        add_child(results, group, checks, code, raw)
        print('  %-11s %6.1fs  %s' % (group, seconds, ' '.join(x['status'][0] for x in checks)), flush=True)
    return parent_report(results, t_all)

if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == '--child':
        group_name, root = sys.argv[2], sys.argv[3]
        group_func, seed = GROUP_FUNCS[group_name]
        checker = Checker(group_name, root, seed)
        try: group_func(checker)
        finally: checker.close()
    else:
        unknown = [g for g in sys.argv[1:] if g not in GROUPS]
        if unknown: sys.exit('unknown group(s) %s; groups: %s' % (unknown, ' '.join(GROUPS)))
        sys.exit(main(sys.argv[1:] or list(GROUPS)))
