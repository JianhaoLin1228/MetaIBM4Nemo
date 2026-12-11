''' legacy_nemo -- the v3 fixtures of test/lecacy_* on the NemoBackend: individuals come from a Nemo indfactory, not from individual(traits_num=...).

    make_legacy_individual(species_id, pheno_names_ls, gender, phenotype_ls)  -- v3 individual(...) + random_init_indi(pheno_var 0) / phenotype_set
    legacy_indfactories(species_2_phenotype_ls, pheno_names_ls)               -- the indfactories of hab_initialize / patch_initialize / meta_initialize
    v3_indfactories(species_2_phenotype_ls, pheno_names_ls, pheno_var_ls, geno_len_ls, mutation_rate)   -- the model scripts: v3 meta_initialize arguments
    Species: continuous quanti, one locus per phenotype axis, Ve = 0, no mutation; founders start at quanti_init_value, so the phenotype is exact.
'''
import tempfile
import bootstrap_metaibm as _bootstrap                # project root on sys.path
from pynemo import _nemo
from pynemo.params import SimParameters
from metaibm.indfactory import indfactory

_nemo.cvar.SILENT_RUN = True                          # no Nemo banner
NEMO_CACHE = tempfile.mkdtemp(prefix='nemo_cache_legacy_')   # Nemo's boot logs, outside the repository
_FACTORIES = {}


def legacy_factory(species_id, pheno_names_ls, init_value_ls=None, seed=1):
    ''' one indfactory per (species, phenotype axes, founder phenotype); RETURN: indfactory '''
    init_value_ls = list(init_value_ls) if init_value_ls is not None else [0.0] * len(pheno_names_ls)
    key = (species_id, tuple(pheno_names_ls), tuple(init_value_ls))
    if key not in _FACTORIES:
        n = len(pheno_names_ls)
        rows = [('replicates', 1), ('generations', 1), ('patch_number', 1), ('patch_capacity', 1), ('aging', 1), ('run_mode', 'silent'),
                ('root_dir', NEMO_CACHE), ('logfile', NEMO_CACHE + '/nemo.log'), ('filename', '%s_%d' % (species_id, len(_FACTORIES))),
                ('quanti_traits', n), ('quanti_loci', n), ('quanti_allele_model', 'continuous'),                       # quanti_loci is the total: one locus per axis
                ('quanti_init_model', 0), ('quanti_init_value', '{{%s}}' % ', '.join('%r' % v for v in init_value_ls)),
                ('quanti_environmental_variance', '{{%s}}' % ', '.join(['0'] * n)), ('quanti_mutation_rate', 0), ('quanti_mutation_variance', 0.01)]
        params = SimParameters()
        for k, v in rows: params.add(k, v)
        _FACTORIES[key] = indfactory(species_id, list(pheno_names_ls), params, seed=seed)
    return _FACTORIES[key]


def make_legacy_individual(species_id='sp1', pheno_names_ls=('phenotype',), gender='female', phenotype_ls=None, home_habitat=0):
    ''' a founder whose phenotype == phenotype_ls exactly (default: all 0); RETURN: individual '''
    indi = legacy_factory(species_id, pheno_names_ls).make_founder(gender, home_habitat)
    if phenotype_ls is not None:
        trait = indi.get_trait('quant')
        for d, value in enumerate(phenotype_ls):                      # phenotype of axis d = allele (strand 0) + allele (strand 1) at its one locus
            pos = trait.get_locus_seq_pos(0, d)
            trait.set_allele_value(pos, 0, value / 2.0)
            trait.set_allele_value(pos, 1, value / 2.0)
        trait.set_value()
    return indi


def v3_indfactories(species_2_phenotype_ls, pheno_names_ls, pheno_var_ls, geno_len_ls, mutation_rate, seed=1):
    ''' the indfactories behind v3 meta_initialize(traits_num, pheno_names_ls, pheno_var_ls, geno_len_ls, reproduce_mode, species_2_phenotype_ls)
        and the birth functions' mutation_rate -- the mapping of test/metaibm-nemo-run/simulate.py (nemo_params): geno_len_ls[0] loci per trait, founders at the species
        phenotype with init variance 0.002025, mutation variance 0.01, environmental variance = pheno_var ** 2 '''
    n, loci = len(pheno_names_ls), int(geno_len_ls[0])
    fmt = lambda v: '{{%s}}' % ', '.join('%g' % x for x in v)
    factories = {}
    for k, mean_ls in enumerate(species_2_phenotype_ls):
        species_id = 'sp%d' % (k + 1)
        rows = [('replicates', 1), ('generations', 1), ('patch_number', 1), ('patch_capacity', 1), ('aging', 1), ('run_mode', 'silent'),
                ('root_dir', NEMO_CACHE), ('logfile', NEMO_CACHE + '/nemo.log'), ('filename', 'v3_' + species_id),
                ('quanti_traits', n), ('quanti_loci', loci * n), ('quanti_allele_model', 'continuous'), ('quanti_init_model', 2),
                ('quanti_init_value', fmt(mean_ls)), ('quanti_init_variance', fmt([0.002025] * n)), ('quanti_mutation_rate', mutation_rate),
                ('quanti_mutation_variance', 0.01), ('quanti_environmental_variance', fmt([v ** 2 for v in pheno_var_ls]))]
        params = SimParameters()
        for key, value in rows: params.add(key, value)
        factories[species_id] = indfactory(species_id, list(pheno_names_ls), params, seed=seed + k)
    return factories


def legacy_indfactories(species_2_phenotype_ls, pheno_names_ls=('phenotype',)):
    ''' {'sp1': ..., 'sp<k+1>': ...}: species k founders at species_2_phenotype_ls[k] (hab_initialize names species "sp<k+1>") '''
    return {'sp%d' % (k + 1): legacy_factory('sp%d' % (k + 1), pheno_names_ls, init_value_ls=mean_ls) for k, mean_ls in enumerate(species_2_phenotype_ls)}
