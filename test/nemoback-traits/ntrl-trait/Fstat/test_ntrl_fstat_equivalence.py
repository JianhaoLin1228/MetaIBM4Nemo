# -*- coding: utf-8 -*-
''' test_ntrl_fstat_equivalence.py -- ntrl F-statistics of MetaIBM4Nemo == Nemo's own fstat / fstWC == R hierfstat, on the same genotypes

    Run (pynemo -> conda env metaibm-nemo-test6; R with hierfstat + jsonlite):
        PYTHONDONTWRITEBYTECODE=1 ~/miniconda3/envs/metaibm-nemo-test6/bin/python -B test_ntrl_fstat_equivalence.py [--rlib <R library>] [nemo] [hierfstat]
    --rlib: an R library that holds hierfstat (if it is not in R's default libraries); without hierfstat the hierfstat group reports SKIP.
    --keep <dir>: keep the datasets, Nemo and hierfstat output in <dir> (reused: Nemo runs append, hierfstat skips datasets it already has).

    Groups:
        nemo        Nemo runs (pynemo NemoSim, stat adlt.fstat adlt.fstWC): 31 hand-picked boundary configs + 30 random ones; at the recorded
                    generations the adults' ntrl genotypes of every patch are read and given to patch_ntrl_statistics (Nemo patch = one habitat)
        hierfstat   the Nemo datasets + 17 synthetic edge cases + 60 structured random datasets -> hierfstat_reference.R; every statistic of every
                    level compared with basic.stats, nb.alleles, wc, varcomp.glob (4 habitat -> patch groupings per dataset)

    Degenerate data (one habitat, every habitat n = 1, monomorphic, every habitat fixed) have 0 / 0 statistics: a difference there is a NOTE
    (by data class), a difference on regular data is a FAIL. Datasets, Nemo output and hierfstat output live in a temporary directory, removed at the end.
'''
import sys
sys.dont_write_bytecode = True
import os, json, time, shutil, tempfile, subprocess, collections
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import test_ntrl_fstat as base                                                     # harness, data generators, data_class, PATCH_STATS
from test_ntrl_fstat import Checker, same, short, data_class, draw_habitat, balding_nichols, PATCH_STATS, META_HIER_STATS, HAB_STATS

PROJECT_ROOT = base.PROJECT_ROOT
GROUPS = ('nemo', 'hierfstat')
R_SCRIPT = HERE / 'hierfstat_reference.R'
NEMO_KEYS = ('adlt.allnbp', 'adlt.allnb', 'adlt.fixlocp', 'adlt.fixloc', 'adlt.ho', 'adlt.hsnei', 'adlt.htnei', 'adlt.fis', 'adlt.fst', 'adlt.fit', 'adlt.fis.WC', 'adlt.fst.WC', 'adlt.fit.WC')

##****************************** datasets on disk ******************************
def groupings(hab_num, rng):
    ''' habitat -> patch partitions for the hierarchy: pairs, random contiguous blocks (2 <= P < H), one patch, one patch per habitat '''
    out = []
    if hab_num >= 3: out.append(('pairs', [h // 2 for h in range(hab_num)]))
    if hab_num >= 3:
        patch_num = int(rng.integers(2, hab_num))
        cut_array = np.sort(rng.choice(np.arange(1, hab_num), size=patch_num - 1, replace=False))
        out.append(('blocks', [int((cut_array <= h).sum()) for h in range(hab_num)]))
    out += [('onepatch', [0] * hab_num), ('singletons', list(range(hab_num)))]
    return out

def save_dataset(data_dir, name, hab_ls, allele_num, extra, rng):
    ''' <name>.npz (habitat genotype arrays), <name>.csv (hierfstat input, allele a -> a + 101), <name>.json '''
    np.savez(data_dir / (name + '.npz'), *hab_ls)
    loci_num = hab_ls[0].shape[1]
    lines = [','.join(['pop'] + ['l%d' % locus for locus in range(loci_num)])]
    for hab_index, genotype_array in enumerate(hab_ls):
        for individual in genotype_array: lines.append(','.join([str(hab_index + 1)] + ['%d' % ((101 + first) * 1000 + 101 + second) for first, second in individual]))
    (data_dir / (name + '.csv')).write_text('\n'.join(lines) + '\n')
    meta = {'ntrl_all': int(allele_num), 'sizes': [int(g.shape[0]) for g in hab_ls], 'L': int(loci_num), 'groupings': groupings(len(hab_ls), rng), **extra}
    (data_dir / (name + '.json')).write_text(json.dumps(meta))

def load_dataset(data_dir, name):
    archive = np.load(data_dir / (name + '.npz'))
    return [archive['arr_%d' % i] for i in range(len(archive.files))], json.loads((data_dir / (name + '.json')).read_text())

def dataset_names(data_dir, kind=None):
    names = sorted(p.stem for p in data_dir.glob('*.npz'))
    return [n for n in names if kind is None or json.loads((data_dir / (n + '.json')).read_text())['kind'] == kind]

##****************************** Nemo runs ******************************
def caps(*capacity): return '{{' + ','.join(map(str, capacity)) + '}}'

def nemo_configs(rng):
    ''' [(tag, Nemo parameters, recorded generations)] '''
    def config(**kwargs):
        params = {'random_seed': int(rng.integers(1, 10 ** 6)), 'generations': 30, 'patch_number': 4, 'patch_capacity': caps(30, 30, 30, 30), 'mating_system': 1,
                  'mean_fecundity': 4, 'dispersal_model': 1, 'dispersal_rate': 0.05, 'ntrl_loci': 10, 'ntrl_all': 10, 'ntrl_mutation_rate': 1e-3,
                  'ntrl_mutation_model': 1, 'ntrl_init_model': 1}
        params.update(kwargs)
        if params['patch_number'] == 1: params['dispersal_rate'] = 0
        return params
    boundary = [
        ('single_patch',        config(patch_number=1, patch_capacity=caps(80)), [1, 15, 30]),
        ('two_equal_nodisp',    config(patch_number=2, patch_capacity=caps(25, 25), dispersal_rate=0, ntrl_mutation_rate=0, generations=300), [1, 50, 300]),
        ('two_unequal_nodisp',  config(patch_number=2, patch_capacity=caps(8, 120), dispersal_rate=0, ntrl_mutation_rate=0, generations=300), [1, 50, 300]),
        ('full_mixing',         config(patch_number=5, patch_capacity=caps(*[40] * 5), dispersal_rate=0.8), [1, 30]),
        ('selfing_full',        config(mating_system=4, mating_proportion=1.0, generations=60), [1, 10, 60]),
        ('selfing_half',        config(mating_system=4, mating_proportion=0.5, generations=60), [1, 60]),
        ('cloning_full_mut',    config(mating_system=5, mating_proportion=1.0, ntrl_mutation_rate=0.05, ntrl_all=50, generations=100), [1, 100]),
        ('cloning_half',        config(mating_system=5, mating_proportion=0.5, generations=60), [1, 60]),
        ('hermaphrodite',       config(mating_system=6, generations=60), [1, 60]),
        ('monogamy',            config(mating_system=3, mating_proportion=1.0), [1, 30]),
        ('polygyny',            config(mating_system=2, mating_proportion=1.0), [1, 30]),
        ('tiny_patches_cap1',   config(mating_system=6, patch_number=12, patch_capacity=caps(*[1] * 12), dispersal_rate=0.3, mean_fecundity=8), [1, 10, 30]),
        ('tiny_patches_cap2',   config(mating_system=6, patch_number=12, patch_capacity=caps(*[2] * 12), dispersal_rate=0.3, mean_fecundity=8), [1, 10, 30]),
        ('mixed_cap1_and_big',  config(mating_system=6, patch_number=6, patch_capacity=caps(1, 1, 2, 50, 150, 3), mean_fecundity=8), [1, 10, 30]),
        ('many_patches',        config(patch_number=60, patch_capacity=caps(*[6] * 60), dispersal_rate=0.01), [1, 30]),
        ('bitstring_K2',        config(ntrl_all=2, ntrl_loci=40), [1, 30]),
        ('bitstring_K2_L1',     config(ntrl_all=2, ntrl_loci=1, patch_capacity=caps(10, 50, 20, 5)), [1, 30]),
        ('bitstring_K2_L70',    config(ntrl_all=2, ntrl_loci=70, patch_capacity=caps(10, 50, 20, 5)), [1, 30]),
        ('K256_L1',             config(ntrl_all=256, ntrl_loci=1, ntrl_mutation_rate=0.1, ntrl_mutation_model=0), [1, 30]),
        ('K3',                  config(ntrl_all=3, ntrl_loci=5, patch_capacity=caps(3, 40, 12, 7)), [1, 30]),
        ('L1_K10',              config(ntrl_loci=1), [1, 30]),
        ('mono_init_no_mut',    config(ntrl_init_model=0, ntrl_mutation_rate=0), [1, 10]),
        ('mono_init_mut',       config(ntrl_init_model=0, ntrl_mutation_rate=0.01, ntrl_all=20), [1, 10, 30]),
        ('high_mut',            config(ntrl_mutation_rate=0.5, ntrl_all=200, ntrl_mutation_model=0), [1, 10]),
        ('ssm_model2',          config(ntrl_mutation_model=2, ntrl_mutation_rate=0.01), [1, 30]),
        ('init_model2',         config(ntrl_init_model=2), [1, 30]),
        ('gen1_unequal',        config(generations=1, patch_capacity=caps(5, 100, 17, 2)), [1]),
        ('stepping_stone',      config(dispersal_model=3, patch_number=8, patch_capacity=caps(*[20] * 8), dispersal_rate=0.1, generations=80), [1, 80]),
        ('propagule_pool',      config(dispersal_model=2, dispersal_propagule_prob=1.0), [1, 30]),
        ('long_drift_fixation', config(patch_number=6, patch_capacity=caps(*[10] * 6), dispersal_rate=0.0, ntrl_mutation_rate=0, generations=400), [100, 400]),
        ('unequal_strong',      config(patch_number=4, patch_capacity=caps(2, 20, 20, 2), dispersal_rate=0.02, generations=50), [1, 50]),
    ]
    random_ls = []
    for index in range(30):
        patch_num = int(rng.choice([1, 2, 3, 4, 6, 10, 16]))
        capacity = [int(rng.choice([4, 20, 60]))] * patch_num if rng.random() < 0.35 else [int(x) for x in rng.integers(1, 81, size=patch_num)]
        mating_system, generations = int(rng.choice([1, 1, 2, 3, 4, 5, 6])), int(rng.choice([2, 20, 60]))
        params = config(generations=generations, patch_number=patch_num, patch_capacity=caps(*capacity), mating_system=mating_system, mean_fecundity=float(rng.choice([2, 4, 8])),
                        dispersal_model=int(rng.choice([1, 1, 3])) if patch_num >= 3 else 1, dispersal_rate=float(rng.choice([0, 0.001, 0.02, 0.2, 0.6])),
                        ntrl_loci=int(rng.choice([1, 2, 5, 12, 30])), ntrl_all=int(rng.choice([2, 3, 5, 10, 40, 256])),
                        ntrl_mutation_rate=float(rng.choice([0, 1e-4, 1e-3, 1e-2, 0.1])), ntrl_mutation_model=int(rng.choice([0, 1, 2])), ntrl_init_model=int(rng.choice([0, 1, 2])))
        if mating_system in (2, 3, 4, 5): params['mating_proportion'] = float(rng.choice([0.2, 0.5, 0.9, 1.0]))
        random_ls.append(('r%02d' % index, params, sorted({1, int(rng.integers(1, generations + 1)), generations})))
    return boundary + random_ls

def child_nemo_run(config_path, data_dir):
    ''' one Nemo config: at the recorded generations save the adults' genotypes of every non-empty patch + Nemo's adlt.fstat / adlt.fstWC row '''
    from pynemo.sim import NemoSim
    cfg = json.loads(Path(config_path).read_text())
    params, run_dir = cfg['params'], Path(tempfile.mkdtemp(prefix='nemo_%s_' % cfg['tag']))
    ini = '\n'.join(['run_mode overwrite', 'root_dir %s' % run_dir, 'filename %s' % cfg['tag'], 'replicates 1', 'breed 1', 'disperse 2', 'aging 3',
                     'save_stats 4', 'stat adlt.fstat adlt.fstWC', 'stat_log_time 1'] + ['%s %s' % kv for kv in params.items()]) + '\n'
    (run_dir / 'run.ini').write_text(ini)
    sim, loci_num, saved = NemoSim(str(run_dir / 'run.ini')), int(params['ntrl_loci']), 0
    rng = np.random.default_rng(params['random_seed'])
    for generation in sim.step_through(int(params['generations'])):
        if generation not in cfg['record']: continue
        row, population, hab_ls = sim.stats.latest, sim.population, []
        for patch_index in range(population.n_patches):
            adults = population[patch_index].adults
            if adults: hab_ls.append(np.array([[[ind.trait(0)._t.get_allele(locus, strand) for strand in (0, 1)] for locus in range(loci_num)] for ind in adults], dtype=int))
        if not hab_ls: continue
        nemo = {key: (None if row.get(key) is None or not np.isfinite(row[key]) else float(row[key])) for key in NEMO_KEYS}
        save_dataset(Path(data_dir), '%s_g%d' % (cfg['tag'], generation), hab_ls, int(params['ntrl_all']), {'kind': 'nemo', 'generation': generation, 'params': params, 'nemo': nemo}, rng)
        saved += 1
    shutil.rmtree(run_dir, ignore_errors=True)
    print('@@SAVED %d' % saved)

##****************************** synthetic datasets ******************************
def structured(rng, sizes, loci_num, allele_num, theta, f):
    base_freq_array = rng.dirichlet(np.ones(allele_num) * 0.7, size=loci_num)
    return [draw_habitat(rng, balding_nichols(rng, base_freq_array, theta), size, f) for size in sizes]

def child_synthetic(data_dir, seed):
    ''' edge cases Nemo does not produce easily + a structured random sweep (theta, f, unequal sizes incl. n = 1) '''
    rng, data_dir = np.random.default_rng(int(seed)), Path(data_dir)
    def g(rows): return base.genotypes(rows)
    edge = {
        'e_all_n1':             ([g([[(i % 3, (i + 1) % 3), (0, i % 2)]]) for i in range(5)], 3),
        'e_some_n1':            ([g([[(0, 1), (1, 1)]]), g([[(2, 2), (0, 1)]])] + structured(rng, [30, 5], 2, 3, 0.1, 0.0), 3),
        'e_all_fixed_same':     ([np.zeros((n, 4, 2), dtype=int) for n in (5, 9, 3)], 4),
        'e_fixed_different':    ([np.full((n, 4, 2), h, dtype=int) for h, n in enumerate((5, 9, 3, 7))], 4),
        'e_all_het_same':       ([np.tile(np.array([[0, 1]] * 3), (n, 1, 1)) for n in (6, 4, 10)], 2),
        'e_het_distinct':       ([np.tile(np.array([[2 * h, 2 * h + 1]] * 3), (n, 1, 1)) for h, n in enumerate((6, 4, 10))], 6),
        'e_K256_max_allele':    ([np.stack([np.full((n, 2), 255), rng.integers(250, 256, size=(n, 2))], axis=1) for n in (4, 7)], 256),
        'e_L1':                 (structured(rng, [12, 3, 40], 1, 5, 0.2, 0.1), 5),
        'e_many_small_habs':    (structured(rng, [3] * 40, 6, 4, 0.1, 0.0), 4),
        'e_two_n1_n200':        ([g([[(0, 1)] * 3])] + structured(rng, [200], 3, 3, 0.0, 0.0), 3),
        'e_identical_habs':     ((lambda x: [x, x.copy(), x.copy()])(structured(rng, [15], 5, 4, 0.0, 0.0)[0]), 4),
        'e_one_locus_fixed':    ([np.concatenate([x, np.zeros((x.shape[0], 1, 2), dtype=int)], axis=1) for x in structured(rng, [10, 20, 5], 3, 4, 0.2, 0.0)], 4),
        'e_negative_fis':       (structured(rng, [20, 25, 15, 30], 6, 6, 0.05, -0.8), 6),
        'e_strong_fst_unequal': (structured(rng, [2, 60, 7, 30, 1, 15], 10, 8, 0.6, 0.3), 8),
        'e_mono_unequal':       ([np.full((n, 5, 2), 2, dtype=int) for n in (3, 40, 7)], 4),
        'e_two_habs_n2':        (structured(rng, [2, 2], 4, 3, 0.3, 0.0), 3),
        'e_unused_states':      (structured(rng, [10, 14, 6], 4, 3, 0.1, 0.1), 40),
    }
    for name, (hab_ls, allele_num) in edge.items(): save_dataset(data_dir, name, hab_ls, allele_num, {'kind': 'edge'}, rng)
    for index in range(60):
        hab_num = int(rng.choice([2, 3, 5, 8, 15]))
        sizes = [int(rng.choice([1, 2, 5, 20, 60]))] * hab_num if rng.random() < 0.3 else [int(x) for x in rng.choice([1, 2, 3, 8, 25, 60], size=hab_num)]
        loci_num, allele_num = int(rng.choice([1, 2, 5, 15])), int(rng.choice([2, 3, 5, 12, 40]))
        theta, f = float(rng.choice([0, 0.01, 0.1, 0.3, 0.8])), float(rng.choice([-0.6, 0, 0, 0.1, 0.5, 1.0]))
        save_dataset(data_dir, 's%02d' % index, structured(rng, sizes, loci_num, allele_num, theta, f), allele_num, {'kind': 'synthetic', 'theta': theta, 'f': f}, rng)
    print('@@SAVED %d' % (len(edge) + 60))

##****************************** comparisons ******************************
class Split:
    ''' regular data -> Checker.compare (PASS / FAIL); degenerate data -> agreement counted by data class, reported as one NOTE per check '''
    def __init__(self, c):
        self.c, self.degenerate = c, collections.OrderedDict()
    def compare(self, check_id, label, ours, ref, kind, tol=1e-12):
        if kind == 'regular': return self.c.compare(check_id, label, ours, ref, tol)
        ok, _ = same(ours, ref, tol)
        tally = self.degenerate.setdefault(check_id, collections.defaultdict(lambda: [0, 0, []]))[kind]
        tally[0 if ok else 1] += 1
        if not ok and len(tally[2]) < 2: tally[2].append('%s: ours %s, reference %s' % (label, short(ours), short(ref)))
    def flush(self):
        self.c.flush()
        for check_id, by_kind in self.degenerate.items():
            differ = {kind: v for kind, v in by_kind.items() if v[1]}
            if differ: self.c.check(check_id + ' -- degenerate data', True, '; '.join('%s: %d equal, %d differ (%s)' % (k, v[0], v[1], ' / '.join(v[2])) for k, v in differ.items()), note=True)
        self.degenerate.clear()

def num(value):
    ''' JSON value (None / 'NA' / 'NaN' strings / nested lists) -> float array '''
    if value is None or isinstance(value, str): return np.float64(np.nan)
    if isinstance(value, list): return np.array([num(v) for v in value], dtype=float)
    return np.float64(value)

def child_compare_nemo(c, data_dir):
    split, gap = Split(c), collections.defaultdict(list)
    names = dataset_names(Path(data_dir), 'nemo')
    configs = sorted({n.rsplit('_g', 1)[0] for n in names})
    class_counter = collections.Counter()
    for name in names:
        hab_ls, meta = load_dataset(Path(data_dir), name)
        allele_num, nemo, sizes = meta['ntrl_all'], meta['nemo'], np.array(meta['sizes'])
        kind = data_class(hab_ls)
        class_counter[kind] += 1
        hab_dir = {'p%d' % i: g for i, g in enumerate(hab_ls)}
        ours = {s: c.patch_stat(hab_dir, allele_num, s) for s in PATCH_STATS}
        for statistic, key in (('allnb', 'adlt.allnb'), ('allnbh', 'adlt.allnbp'), ('fixloc', 'adlt.fixloc'), ('fixloch', 'adlt.fixlocp')):
            split.compare('E1 allnb, allnbh, fixloc, fixloch == Nemo allnb, allnbp, fixloc, fixlocp (any sizes)', '%s:%s' % (name, statistic), ours[statistic], num(nemo[key]), kind)
        for statistic, key in (('fis_wc', 'adlt.fis.WC'), ('fst_wc', 'adlt.fst.WC'), ('fit_wc', 'adlt.fit.WC')):
            split.compare('E2 fis_wc, fst_wc, fit_wc == Nemo fis.WC, fst.WC, fit.WC (any sizes)', '%s:%s' % (name, statistic), ours[statistic], num(nemo[key]), kind, tol=1e-10)
        if len(hab_ls) > 1 and sizes.mean() > 1:
            split.compare('E3 ho_wc (all individuals pooled) == Nemo ho (any sizes)', name, ours['ho_wc'], num(nemo['adlt.ho']), kind)
        equal = bool((sizes == sizes[0]).all())
        for statistic, key in (('ho', 'adlt.ho'), ('hs_nei', 'adlt.hsnei'), ('ht_nei', 'adlt.htnei'), ('fis_nei', 'adlt.fis'), ('fst_nei', 'adlt.fst'), ('fit_nei', 'adlt.fit')):
            if equal: split.compare('E4 ho, hs_nei, ht_nei, fis_nei, fst_nei, fit_nei == Nemo ho, hsnei, htnei, fis, fst, fit (equal habitat sizes)', '%s:%s' % (name, statistic), ours[statistic], num(nemo[key]), kind, tol=1e-10)
            elif kind == 'regular' and nemo[key] is not None: gap[statistic].append(abs(ours[statistic] - nemo[key]))
        n_tilde = len(sizes) / (1 / sizes).sum()
        if n_tilde > 1 and nemo['adlt.hsnei'] is not None:                                # Nemo raw hs = hsnei (n - 1) / n + ho / 2n, ho pooled
            split.compare('E5 hs (raw) == Nemo raw hs taken back out of hsnei (any sizes)', name, ours['hs'], nemo['adlt.hsnei'] * (n_tilde - 1) / n_tilde + nemo['adlt.ho'] / (2 * n_tilde), kind, tol=1e-10)
    split.flush()
    c.check('E6 Nemo datasets', True, '%d configs, %d datasets; data classes %s' % (len(configs), len(names), dict(class_counter)), note=True)
    c.check('E7 unequal habitat sizes, regular data: ours (hierfstat convention: every habitat counts equally) vs Nemo (ho, ht pooled over individuals)', True,
            '; '.join('%s n %d, max |diff| %.3g, median %.2g' % (s, len(v), max(v), np.median(v)) for s, v in gap.items()) or 'none', note=True)

def child_compare_hierfstat(c, data_dir):
    split = Split(c)
    data_dir = Path(data_dir)
    names = [n for n in dataset_names(data_dir) if (data_dir / (n + '.hier.json')).exists()]
    errors, used, grouping_n = collections.Counter(), collections.Counter(), 0
    for name in names:
        hab_ls, meta = load_dataset(data_dir, name)
        allele_num, loci_num, hab_num = meta['ntrl_all'], meta['L'], len(hab_ls)
        ref = json.loads((data_dir / (name + '.hier.json')).read_text())
        if 'error' in ref:
            errors['hierfstat stopped on the dataset: ' + str(ref['error'])[:50]] += 1
            continue
        kind = data_class(hab_ls)
        used[meta['kind']] += 1
        hab_dir = {'h%d' % i: g for i, g in enumerate(hab_ls)}
        ours = {s: c.patch_stat(hab_dir, allele_num, s) for s in PATCH_STATS}
        hab_ours = [{s: c.hab_stat(g, allele_num, s) for s in HAB_STATS} for g in hab_ls]

        basic = ref['basic']
        if 'error' in basic: errors['basic.stats: ' + basic['error'][:50]] += 1
        else:
            freq_array = np.array(num(basic['freq'])).reshape(hab_num, loci_num, allele_num)
            ho_pop, hs_pop = np.array(num(basic['Ho_pop'])).reshape(loci_num, hab_num), np.array(num(basic['Hs_pop'])).reshape(loci_num, hab_num)
            overall = {k: num(v) for k, v in basic['overall'].items()}
            for h in range(hab_num):
                label = '%s:h%d' % (name, h)
                hab_kind = 'habitat n = 1' if hab_ls[h].shape[0] == 1 else ('habitat monomorphic' if all(len(set(hab_ls[h][:, locus, :].ravel().tolist())) == 1 for locus in range(loci_num)) else 'regular')
                split.compare('F1 habitat freq_array == basic.stats pop.freq', label, hab_ours[h]['freq_array'], freq_array[h], 'regular', tol=1e-14)
                split.compare('F2 habitat ho_array, hs_nei_array == basic.stats Ho, Hs of that pop', label, np.r_[hab_ours[h]['ho_array'], hab_ours[h]['hs_nei_array']], np.r_[ho_pop[:, h], hs_pop[:, h]], hab_kind)
                split.compare('F2 habitat ho, hs_nei, fis_nei == means over loci of basic.stats Ho, Hs; 1 - Ho / Hs', label, [hab_ours[h]['ho'], hab_ours[h]['hs_nei'], hab_ours[h]['fis_nei']],
                              [ho_pop[:, h].mean(), hs_pop[:, h].mean(), 1 - ho_pop[:, h].mean() / hs_pop[:, h].mean()], hab_kind)
                hs_raw = 1 - (freq_array[h] ** 2).sum(axis=1)
                split.compare('F3 habitat raw hs_array, hs, fis == from pop.freq (1 - sum p^2) and Ho', label, np.r_[hab_ours[h]['hs_array'], hab_ours[h]['hs'], hab_ours[h]['fis']],
                              np.r_[hs_raw, hs_raw.mean(), 1 - ho_pop[:, h].mean() / hs_raw.mean()], hab_kind)
            split.compare('F4 patch freq_array == mean over pops of pop.freq', name, ours['freq_array'], freq_array.mean(axis=0), 'regular', tol=1e-14)
            split.compare('F5 ho_array, hs_nei_array, ht_nei_array == basic.stats perloc Ho, Hs, Ht', name, np.r_[ours['ho_array'], ours['hs_nei_array'], ours['ht_nei_array']],
                          np.r_[num(basic['perloc_Ho']), num(basic['perloc_Hs']), num(basic['perloc_Ht'])], kind)
            split.compare('F6 ho, hs_nei, ht_nei, fis_nei, fst_nei == basic.stats overall Ho, Hs, Ht, Fis, Fst; fit_nei == 1 - Ho / Ht', name,
                          [ours['ho'], ours['hs_nei'], ours['ht_nei'], ours['fis_nei'], ours['fst_nei'], ours['fit_nei']],
                          [overall['Ho'], overall['Hs'], overall['Ht'], overall['Fis'], overall['Fst'], 1 - overall['Ho'] / overall['Ht']], kind)
            hs_raw_array = (1 - (freq_array ** 2).sum(axis=2)).mean(axis=0)
            ht_raw_array = 1 - (freq_array.mean(axis=0) ** 2).sum(axis=1)
            split.compare('F7 raw hs_array, ht_array, hs, ht, fis, fst, fit == from pop.freq and Ho', name,
                          np.r_[ours['hs_array'], ours['ht_array'], ours['hs'], ours['ht'], ours['fis'], ours['fst'], ours['fit']],
                          np.r_[hs_raw_array, ht_raw_array, hs_raw_array.mean(), ht_raw_array.mean(), 1 - overall['Ho'] / hs_raw_array.mean(),
                                1 - hs_raw_array.mean() / ht_raw_array.mean(), 1 - overall['Ho'] / ht_raw_array.mean()], kind)

        alleles = ref['alleles']
        if 'error' in alleles: errors['nb.alleles: ' + alleles['error'][:50]] += 1
        else:
            hab_alleles, pooled = np.array(num(alleles['hab'])).reshape(loci_num, hab_num).T, np.atleast_1d(num(alleles['pooled']))
            split.compare('F8 allele counts == nb.alleles: allele_num_array, allnb, fixloc (pooled); hab_allele_num_array, allnbh, fixloch; habitat allele_num_array, allnb, fixloc', name,
                          np.r_[ours['allele_num_array'], ours['allnb'], ours['fixloc'], ours['hab_allele_num_array'].ravel(), ours['allnbh'], ours['fixloch'],
                                np.ravel([[h['allnb'], h['fixloc']] for h in hab_ours]), np.ravel([h['allele_num_array'] for h in hab_ours])],
                          np.r_[pooled, pooled.mean(), (pooled == 1).sum(), hab_alleles.ravel(), hab_alleles.mean(), (hab_alleles == 1).sum() / hab_num,
                                np.ravel([[row.mean(), (row == 1).sum()] for row in hab_alleles]), hab_alleles.ravel()], 'regular', tol=0)

        wc = ref['wc']
        if 'error' in wc: errors['wc: ' + wc['error'][:50]] += 1
        else:                                                                         # hierfstat wc ran on the polymorphic loci only
            siga, sigb, sigw = (np.atleast_1d(num(wc[key])) for key in ('siga', 'sigb', 'sigw'))
            poly = np.atleast_1d(np.array(wc['loci'], dtype=int)) - 1
            mono = np.setdiff1d(np.arange(loci_num), poly)
            split.compare('F9 fst_wc, fis_wc == wc FST, FIS; fit_wc == (sum a + sum b) / sum (a + b + c)', name, [ours['fst_wc'], ours['fis_wc'], ours['fit_wc']],
                          [num(wc['FST']), num(wc['FIS']), (np.nansum(siga) + np.nansum(sigb)) / (np.nansum(siga) + np.nansum(sigb) + np.nansum(sigw))], kind, tol=1e-10)
            split.compare('F10 ho_wc_array, hs_wc_array, ht_wc_array == wc sigma.loc lsigw, lsigb + lsigw, lsiga + lsigb + lsigw (polymorphic loci); 0 at loci with one allele', name,
                          np.r_[ours['ho_wc_array'][poly], ours['hs_wc_array'][poly], ours['ht_wc_array'][poly], ours['ho_wc_array'][mono], ours['hs_wc_array'][mono], ours['ht_wc_array'][mono]],
                          np.r_[sigw, sigb + sigw, siga + sigb + sigw, np.zeros(3 * len(mono))], kind, tol=1e-10)

        for grouping_name, hier in ref['hier'].items():
            grouping_n += 1
            patch_of_hab = np.atleast_1d(np.array(hier['patch_of_hab'], dtype=int))
            meta_dir = collections.OrderedDict()
            for h, patch_index in enumerate(patch_of_hab): meta_dir.setdefault('p%d' % patch_index, {})['h%d' % h] = hab_ls[h]
            patch_num = len(meta_dir)
            hier_ours = {s: c.meta_stat(meta_dir, allele_num, s) for s in META_HIER_STATS}
            label = '%s:%s' % (name, grouping_name)
            vc = hier['varcomp']
            if 'error' in vc: errors['varcomp.glob: ' + vc['error'][:50]] += 1
            else:
                loci_eff = 2 if loci_num == 1 else loci_num                                  # one locus: hierfstat ran on the locus and its copy
                sigma = np.atleast_1d(num(vc['overall'])) / loci_eff                         # patch, habitat, individual, within individual
                f_matrix = np.array(num(vc['F'])).reshape(3, 3)
                no_replication = patch_num in (1, hab_num)
                check_kind = 'one patch or one habitat per patch' if no_replication else kind
                split.compare('F11 hi_yang, hh_yang, hp_yang, hm_yang == varcomp.glob overall (summed from the within-individual component up) / L', label,
                              [hier_ours[s] for s in ('hi_yang', 'hh_yang', 'hp_yang', 'hm_yang')], [sigma[3], sigma[2:].sum(), sigma[1:].sum(), sigma.sum()], check_kind, tol=1e-10)
                split.compare('F12 f_ih_yang, f_ip_yang, f_im_yang, f_hp_yang, f_hm_yang, f_pm_yang == varcomp.glob F', label,
                              [hier_ours[s] for s in ('f_ih_yang', 'f_ip_yang', 'f_im_yang', 'f_hp_yang', 'f_hm_yang', 'f_pm_yang')],
                              [f_matrix[2, 2], f_matrix[1, 2], f_matrix[0, 2], f_matrix[1, 1], f_matrix[0, 1], f_matrix[0, 0]], check_kind, tol=1e-10)
            if 'error' not in basic:
                freq_array = np.array(num(basic['freq'])).reshape(hab_num, loci_num, allele_num)
                ho_pop = np.array(num(basic['Ho_pop'])).reshape(loci_num, hab_num)
                patch_index_ls = sorted(set(patch_of_hab.tolist()))
                members = [np.flatnonzero(patch_of_hab == p) for p in patch_index_ls]
                hi = np.mean([ho_pop[:, m].mean() for m in members])
                hh = np.mean([(1 - (freq_array[m] ** 2).sum(axis=2)).mean() for m in members])
                patch_freq = [freq_array[m].mean(axis=0) for m in members]
                hp = np.mean([(1 - (pf ** 2).sum(axis=1)).mean() for pf in patch_freq])
                hm = (1 - (np.mean(patch_freq, axis=0) ** 2).sum(axis=1)).mean()
                split.compare('F13 raw hierarchy hi, hh, hp, hm and its six F == from basic.stats Ho and pop.freq (within patch, then over patches)', label,
                              [hier_ours[s] for s in ('hi', 'hh', 'hp', 'hm', 'f_ih', 'f_ip', 'f_im', 'f_hp', 'f_hm', 'f_pm')],
                              [hi, hh, hp, hm, 1 - hi / hh, 1 - hi / hp, 1 - hi / hm, 1 - hh / hp, 1 - hh / hm, 1 - hp / hm], kind)
            patch_alleles = hier['patch_alleles']
            if isinstance(patch_alleles, dict) and 'error' in patch_alleles: errors['nb.alleles by patch: ' + patch_alleles['error'][:50]] += 1
            else:
                patch_alleles = np.array(num(patch_alleles)).reshape(loci_num, patch_num).T
                split.compare('F14 patch_allele_num_array, allnbp, fixlocp == nb.alleles with pop = patch', label,
                              np.r_[hier_ours['patch_allele_num_array'].ravel(), hier_ours['allnbp'], hier_ours['fixlocp']],
                              np.r_[patch_alleles.ravel(), patch_alleles.mean(), (patch_alleles == 1).sum(axis=1).mean()], 'regular', tol=0)
    split.flush()
    c.check('F15 datasets compared with hierfstat', True, '%d datasets %s, %d groupings; hierfstat %s' % (len(names), dict(used), grouping_n,
            json.loads((data_dir / (names[0] + '.hier.json')).read_text()).get('version') if names else '-'), note=True)
    if errors: c.check('F16 hierfstat errors (no reference value for these)', True, '; '.join('%s x %d' % kv for kv in errors.items()), note=True)

##****************************** parent ******************************
def hierfstat_available(rlib):
    if not shutil.which('Rscript'): return False, 'Rscript not found'
    lib = 'if (nzchar("%s")) .libPaths(c("%s", .libPaths())); ' % (rlib, rlib)
    result = subprocess.run(['Rscript', '-e', lib + 'suppressMessages({library(hierfstat); library(jsonlite)}); cat(as.character(packageVersion("hierfstat")))'], capture_output=True, text=True)
    return result.returncode == 0, (result.stdout.strip() or result.stderr.strip()[-200:])

def main(groups, rlib, keep=''):
    base.print_header()
    script = Path(__file__).resolve()
    results, t_all = [], time.time()
    work = Path(keep) if keep else Path(tempfile.mkdtemp(prefix='ntrl_equivalence_'))
    data_dir = work / 'data'
    data_dir.mkdir(parents=True, exist_ok=True)
    try:
        if 'nemo' in groups:
            rng = np.random.default_rng(2026)
            t0, saved, failed, empty = time.time(), 0, [], []
            for tag, params, record in nemo_configs(rng):
                config_path = work / ('%s.json' % tag)
                config_path.write_text(json.dumps({'tag': tag, 'params': params, 'record': record}))
                _, raw, code, _ = base.run_child(script, ['nemo-run', config_path, data_dir], timeout=900)
                if code != 0 or '@@SAVED' not in raw: failed.append('%s: %s' % (tag, raw.strip().splitlines()[-1][:120] if raw.strip() else 'exit %s' % code))
                else:
                    saved += int(raw.split('@@SAVED')[1].split()[0])
                    if raw.split('@@SAVED')[1].split()[0] == '0': empty.append(tag)
            print('  nemo runs   %6.1fs  %d datasets, %d configs failed' % (time.time() - t0, saved, len(failed)), flush=True)
            if failed: results.append({'group': 'nemo', 'id': 'nemo runs', 'status': 'FAIL', 'detail': '; '.join(failed)})
            if empty: results.append({'group': 'nemo', 'id': 'E0 configs without adults at any recorded generation (no dataset)', 'status': 'NOTE', 'detail': ', '.join(empty)})
            checks, raw, code, seconds = base.run_child(script, ['compare-nemo', PROJECT_ROOT, data_dir])
            base.add_child(results, 'nemo', checks, code, raw)
            print('  nemo        %6.1fs  %s' % (seconds, ' '.join(x['status'][0] for x in checks)), flush=True)
        if 'hierfstat' in groups:
            ok, version = hierfstat_available(rlib)
            if not ok:
                results.append({'group': 'hierfstat', 'id': 'hierfstat', 'status': 'NOTE', 'detail': 'SKIP: hierfstat not loadable (%s); pass --rlib <R library>' % version})
            else:
                _, raw, code, _ = base.run_child(script, ['synthetic', data_dir, 77])
                if code != 0: results.append({'group': 'hierfstat', 'id': 'synthetic datasets', 'status': 'FAIL', 'detail': raw[-400:]})
                t0 = time.time()
                r_run = subprocess.run(['Rscript', str(R_SCRIPT), str(data_dir), rlib], capture_output=True, text=True)
                print('  hierfstat R %6.1fs  exit %d' % (time.time() - t0, r_run.returncode), flush=True)
                if r_run.returncode != 0: results.append({'group': 'hierfstat', 'id': 'Rscript', 'status': 'FAIL', 'detail': r_run.stderr[-600:]})
                checks, raw, code, seconds = base.run_child(script, ['compare-hierfstat', PROJECT_ROOT, data_dir])
                base.add_child(results, 'hierfstat', checks, code, raw)
                print('  hierfstat   %6.1fs  %s' % (seconds, ' '.join(x['status'][0] for x in checks)), flush=True)
    finally:
        if not keep: shutil.rmtree(work, ignore_errors=True)
    return base.parent_report(results, t_all)

if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == '--child':
        mode = sys.argv[2]
        if mode == 'nemo-run': child_nemo_run(sys.argv[3], sys.argv[4])
        elif mode == 'synthetic': child_synthetic(sys.argv[3], sys.argv[4])
        else:
            checker = Checker(mode.split('-')[1], sys.argv[3], 1)
            try: {'compare-nemo': child_compare_nemo, 'compare-hierfstat': child_compare_hierfstat}[mode](checker, sys.argv[4])
            finally: checker.close()
    else:
        argv = sys.argv[1:]
        option = {'--rlib': '', '--keep': ''}
        for name in option:
            if name in argv:
                position = argv.index(name)
                option[name] = argv[position + 1]
                del argv[position:position + 2]
        unknown = [g for g in argv if g not in GROUPS]
        if unknown: sys.exit('unknown group(s) %s; groups: %s' % (unknown, ' '.join(GROUPS)))
        sys.exit(main(argv or list(GROUPS), option['--rlib'], option['--keep']))
