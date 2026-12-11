# -*- coding: utf-8 -*-
import numpy as np

from .habitat_ntrl import habitat_ntrl

from typing import TYPE_CHECKING
if TYPE_CHECKING: from .patch import patch

class patch_ntrl:
    ''' MIXIN ntrl methods into patch (stateless): collect and summarise the genotypes of one species in every habitat of one patch (one deme per habitat);
        FROM Host: self.set = {hab_name: habitat} '''

    def get_patch_ntrl_genotype_arrays(self: 'patch', species_id, pool_name=('microsite_individuals', )):
        ''' RETURN: {hab_name: np.ndarray (n, ntrl_loci, 2)}; habitats without species_id are left out ({} when none holds it) '''
        genotype_array_dir = {}
        for hab_name, hab_object in self.set.items():
            genotype_array = hab_object.get_hab_ntrl_genotype_array(species_id, pool_name)
            if genotype_array is not None: genotype_array_dir[hab_name] = genotype_array
        return genotype_array_dir

    @staticmethod
    def patch_ntrl_statistics(genotype_array_dir, ntrl_all, statistic):
        ''' {hab_name: (n, L, 2)} -> habitats as demes (Nemo's patches); 
        statistic = 'freq_array' / 'ho_array' / 'ho' / 'hs_array' / 'hs' / 'ht_array' / 'ht' / 'fis' / 'fst' / 'fit' (uncorrected)
                    'hs_nei_array' / 'hs_nei' / 'ht_nei_array' / 'ht_nei' / 'fis_nei' / 'fst_nei' / 'fit_nei' (Nei & Chesser (1983) corrected)
                    'ho_wc_array' / 'ho_wc' / 'hs_wc_array' / 'hs_wc' / 'ht_wc_array' / 'ht_wc' / 'fis_wc' / 'fst_wc' / 'fit_wc' (Weir & Cockerham (1984) corrected)
                    'allele_num_array' / 'allnb' / 'hab_allele_num_array' / 'allnbh' / 'fixloc' / 'fixloch' '''
        if not genotype_array_dir:                return np.nan                                                 # no habitat holds this species: every statistic is nan
        
        genotype_array_ls = list(genotype_array_dir.values())
        individual_num_array = np.array([genotype_array.shape[0] for genotype_array in genotype_array_ls]) # (H, ) individuals per habitat
        harmonic_individual_num = len(individual_num_array) / (1 / individual_num_array).sum()             # harmonic mean of the habitat sizes
        if statistic in ('freq_array', 'ht_array', 'ht', 'ht_nei_array', 'ht_nei', 'fst', 'fst_nei', 'fit', 'fit_nei', 'allele_num_array', 'allnb', 'fixloc'): freq_array = patch_ntrl._patch_ntrl_allele_freq(genotype_array_ls, ntrl_all)
        if statistic in ('ho_array', 'ho', 'hs_nei_array', 'hs_nei', 'ht_nei_array', 'ht_nei', 'fis', 'fis_nei', 'fst_nei', 'fit', 'fit_nei'): ho_array = patch_ntrl._patch_ntrl_observed_heterozygosity(genotype_array_ls, ntrl_all)
        if statistic in ('hs_array', 'hs', 'hs_nei_array', 'hs_nei', 'ht_nei_array', 'ht_nei', 'fis', 'fis_nei', 'fst', 'fst_nei', 'fit_nei'): hs_array = patch_ntrl._patch_ntrl_expected_heterozygosity(genotype_array_ls, ntrl_all)
        if statistic in ('hs_nei_array', 'hs_nei', 'ht_nei_array', 'ht_nei', 'fis_nei', 'fst_nei', 'fit_nei'):                                 hs_nei_array = patch_ntrl._patch_ntrl_expected_heterozygosity_nei(hs_array, ho_array, harmonic_individual_num)
        if statistic in ('ht_array', 'ht', 'ht_nei_array', 'ht_nei', 'fst', 'fst_nei', 'fit', 'fit_nei'):                                      ht_array = patch_ntrl._patch_ntrl_total_expected_heterozygosity(freq_array)
        if statistic in ('ht_nei_array', 'ht_nei', 'fst_nei', 'fit_nei'):                                                                      ht_nei_array = patch_ntrl._patch_ntrl_total_expected_heterozygosity_nei(ht_array, hs_nei_array, ho_array, harmonic_individual_num, len(individual_num_array))
        if statistic in ('ho_wc_array', 'ho_wc', 'hs_wc_array', 'hs_wc', 'ht_wc_array', 'ht_wc', 'fis_wc', 'fst_wc', 'fit_wc'):                                wc_array = patch_ntrl._patch_ntrl_wc_variance_components(genotype_array_ls, ntrl_all)
        if statistic in ('allele_num_array', 'allnb', 'fixloc'):                                                                               allele_num_array = patch_ntrl._patch_ntrl_allele_num(freq_array)
        if statistic in ('hab_allele_num_array', 'allnbh', 'fixloch'):                                                                         hab_allele_num_array = patch_ntrl._patch_ntrl_hab_allele_num(genotype_array_ls, ntrl_all)
        
        if statistic == 'freq_array':             return freq_array                                                    # AVOH       --- allele frequencies averaged over habitats, shape=(L, ntrl_all)
        elif statistic == 'ho_array':             return ho_array                                                      # AVOH       --- each-locus observed heterozygosity averaged over habitats, shape=(L, )
        elif statistic == 'ho':                   return ho_array.mean()                                               # AVOH       --- hierfstat's Ho: observed heterozygosity averaged over habitats and loci, shape=()
        elif statistic == 'hs_array':             return hs_array                                                      # AVOH       RAW each-locus expected heterozygosity within habitats, averaged over habitats, shape=(L, )
        elif statistic == 'hs':                   return hs_array.mean()                                               # AVOH       RAW within-habitat expected heterozygosity averaged over loci, shape=()
        elif statistic == 'ht_array':             return ht_array                                                      # TOTAL      RAW each-locus total expected heterozygosity from the habitat-averaged frequencies, shape=(L, )
        elif statistic == 'ht':                   return ht_array.mean()                                               # TOTAL      RAW total expected heterozygosity averaged over loci, shape=()
        elif statistic == 'fis':                  return 1 - ho_array.mean() / hs_array.mean()                         # AVOH       RAW uncorrected fis = 1 - ho / hs, shape=()
        elif statistic == 'fst':                  return 1 - hs_array.mean() / ht_array.mean()                         # AVOH/TOTAL RAW uncorrected fst = 1 - hs / ht, shape=()
        elif statistic == 'fit':                  return 1 - ho_array.mean() / ht_array.mean()                         # TOTAL      RAW uncorrected fit = 1 - ho / ht, shape=()
      
        elif statistic == 'hs_nei_array':         return hs_nei_array                                                  # AVOH       NEI each-locus hs, Nei & Chesser (1983) corrected, shape=(L, )
        elif statistic == 'hs_nei':               return hs_nei_array.mean()                                           # AVOH       NEI hierfstat's Hs: corrected hs averaged over loci, shape=()
        elif statistic == 'ht_nei_array':         return ht_nei_array                                                  # TOTAL      NEI each-locus ht, Nei & Chesser (1983) corrected, shape=(L, )
        elif statistic == 'ht_nei':               return ht_nei_array.mean()                                           # TOTAL      NEI hierfstat's Ht: corrected ht averaged over loci, shape=()
        elif statistic == 'fis_nei':              return 1 - ho_array.mean() / hs_nei_array.mean()                     # AVOH       NEI hierfstat's Fis: 1 - ho / hs_nei, shape=(); nan when hs_nei = 0
        elif statistic == 'fst_nei':              return 1 - hs_nei_array.mean() / ht_nei_array.mean()                 # AVOH/TOTAL NEI hierfstat's Fst: 1 - hs_nei / ht_nei, shape=(); nan when ht_nei = 0
        elif statistic == 'fit_nei':              return 1 - ho_array.mean() / ht_nei_array.mean()                     # TOTAL      NEI corrected fit = 1 - ho / ht_nei, shape=(); nan when ht_nei = 0
      
        elif statistic == 'ho_wc_array':          return wc_array[0]                                                   # WEIGHTED   WC  each-locus c: observed heterozygosity weighted by habitat sizes, shape=(L, )
        elif statistic == 'ho_wc':                return wc_array[0].mean()                                            # WEIGHTED   WC  ho_wc = c averaged over loci, shape=()
        elif statistic == 'hs_wc_array':          return wc_array[:2].sum(axis=0)                                      # WEIGHTED   WC  each-locus b + c: expected heterozygosity within habitats, shape=(L, )
        elif statistic == 'hs_wc':                return wc_array[:2].sum(axis=0).mean()                               # WEIGHTED   WC  hs_wc = b + c averaged over loci, shape=()
        elif statistic == 'ht_wc_array':          return wc_array.sum(axis=0)                                          # WEIGHTED   WC  each-locus a + b + c: total expected heterozygosity, shape=(L, )
        elif statistic == 'ht_wc':                return wc_array.sum(axis=0).mean()                                   # WEIGHTED   WC  ht_wc = a + b + c averaged over loci, shape=()
        elif statistic == 'fis_wc':               return wc_array[1].mean() / wc_array[:2].sum(axis=0).mean()          # WEIGHTED   WC  Nemo's fis.WC, hierfstat's wc FIS: f = b / (b + c), shape=()
        elif statistic == 'fst_wc':               return wc_array[2].mean() / wc_array.sum(axis=0).mean()              # WEIGHTED   WC  Nemo's fst.WC, hierfstat's wc FST: theta = a / (a + b + c), shape=()
        elif statistic == 'fit_wc':               return 1 - wc_array[0].mean() / wc_array.sum(axis=0).mean()          # WEIGHTED   WC  Nemo's fit.WC: F = (a + b) / (a + b + c) = 1 - c / (a + b + c), shape=()
      
        elif statistic == 'allele_num_array':     return allele_num_array                                              # TOTAL      --- each-locus allele number of the pooled habitats, shape=(L, )
        elif statistic == 'allnb':                return allele_num_array.mean()                                       # TOTAL      --- Nemo's allnb: pooled allele number averaged over loci, shape=()
        elif statistic == 'hab_allele_num_array': return hab_allele_num_array                                          # EHAB       --- each-locus allele number within each habitat, shape=(H, L)
        elif statistic == 'allnbh':               return hab_allele_num_array.mean()                                   # AVOH       --- Nemo's allnbp: allele number within habitats, averaged over loci and habitats, shape=()
        elif statistic == 'fixloc':               return (allele_num_array == 1).sum()                                 # TOTAL      --- Nemo's fixloc: number of loci fixed in the pooled habitats, shape=()
        elif statistic == 'fixloch':              return (hab_allele_num_array == 1).sum() / len(individual_num_array) # AVOH       --- Nemo's fixlocp: number of fixed loci per habitat, averaged over habitats, shape=()
        else: raise ValueError(f"Unsupported ntrl statistic: {statistic}")

    @staticmethod
    def _patch_ntrl_allele_freq(genotype_array_ls, ntrl_all):
        ''' H x (n, L, 2) genotypes -> (L, ntrl_all) allele frequencies averaged over habitats '''
        return np.mean([habitat_ntrl.hab_ntrl_statistics(genotype_array, ntrl_all, 'freq_array') for genotype_array in genotype_array_ls], axis=0)

    @staticmethod
    def _patch_ntrl_observed_heterozygosity(genotype_array_ls, ntrl_all):
        ''' H x (n, L, 2) genotypes -> (L, ) Ho averaged over habitats '''
        return np.mean([habitat_ntrl.hab_ntrl_statistics(genotype_array, ntrl_all, 'ho_array') for genotype_array in genotype_array_ls], axis=0)

    @staticmethod
    def _patch_ntrl_expected_heterozygosity(genotype_array_ls, ntrl_all):
        ''' H x (n, L, 2) genotypes -> (L, ) Hs within habitats, averaged over habitats '''
        return np.mean([habitat_ntrl.hab_ntrl_statistics(genotype_array, ntrl_all, 'hs_array') for genotype_array in genotype_array_ls], axis=0)

    @staticmethod
    def _patch_ntrl_expected_heterozygosity_nei(hs_array, ho_array, harmonic_individual_num):
        ''' (L, ) Hs, (L, ) Ho, harmonic mean habitat size n_h -> (L, ) Nei & Chesser (1983) corrected Hs = n_h/(n_h-1) * (Hs - Ho/(2n_h)); nan when n_h = 1 '''
        return harmonic_individual_num / (harmonic_individual_num - 1) * (hs_array - ho_array / (2 * harmonic_individual_num))

    @staticmethod
    def _patch_ntrl_total_expected_heterozygosity(freq_array):
        ''' (L, ntrl_all) habitat-averaged frequencies -> (L, ) Ht = 1 - sum(p_a ** 2) '''
        return 1 - (freq_array ** 2).sum(axis=1)

    @staticmethod
    def _patch_ntrl_total_expected_heterozygosity_nei(ht_array, hs_nei_array, ho_array, harmonic_individual_num, hab_num):
        ''' (L, ) Ht, Hs_nei, Ho, n_h, H habitats -> (L, ) Nei & Chesser (1983) corrected Ht = Ht + Hs_nei/(n_h H) - Ho/(2 n_h H) '''
        return ht_array + hs_nei_array / (harmonic_individual_num * hab_num) - ho_array / (2 * harmonic_individual_num * hab_num)

    @staticmethod
    def _patch_ntrl_wc_variance_components(genotype_array_ls, ntrl_all):
        ''' H x (n, L, 2) genotypes, number of alleles -> (3, L) Weir & Cockerham (1984) variance components c, b, a: within individuals, among individuals within habitats, among habitats; summed over alleles, each locus; nan when a level has no replication '''
        n_h_array = np.array([genotype_array.shape[0] for genotype_array in genotype_array_ls])                                                   # individuals in each habitat                                       shape = (H, )
        H = len(genotype_array_ls)                                                                                                                # number of habitats                                                shape = ()
        n_bar = patch_ntrl._patch_ntrl_wc_average_sample_size_n_bar(n_h_array)                                                                    # average sample size                                               shape = ()
        if H == 1 or n_bar == 1: return np.full((3, genotype_array_ls[0].shape[1]), np.nan)                                                       # H - 1 = 0 or n_bar - 1 = 0: no replication                        shape = (3, L)
        
        n_c = patch_ntrl._patch_ntrl_wc_effective_sample_size_n_c(n_h_array, n_bar)                                                               # effective average sample size                                     shape = ()
        p_h_array = np.array([habitat_ntrl.hab_ntrl_statistics(genotype_array, ntrl_all, 'freq_array') for genotype_array in genotype_array_ls])  # frequency of allele u in each habitat                             shape = (H, L, ntrl_all)
        h_h_array = patch_ntrl._patch_ntrl_wc_heterozygote_frequency_h_h_array(genotype_array_ls, ntrl_all)                                       # proportion of individuals heterozygous in each habitat            shape = (H, L, ntrl_all)
        p_bar_array = patch_ntrl._patch_ntrl_wc_average_allele_frequency_p_bar_array(p_h_array, n_h_array)                                        # allele frequency weighted by habitat sizes                        shape = (L, ntrl_all)
        s2_array = patch_ntrl._patch_ntrl_wc_allele_frequency_variance_s2_array(p_h_array, p_bar_array, n_h_array, n_bar)                         # weighted variance of allele frequencies over habitats             shape = (L, ntrl_all)
        h_bar_array = patch_ntrl._patch_ntrl_wc_average_heterozygote_frequency_h_bar_array(h_h_array, n_h_array, n_bar)                           # heterozygote proportion weighted by habitat sizes                 shape = (L, ntrl_all)

        # pq_bar_array            = p_bar * (1 - p_bar) - (H - 1) / H * s2    = sum_h n_h p_h (1 - p_h) / (H n_bar); float cancellation, ~1e-15 error
        # within-habitat variance = total variance - between-habitat variance = mean of p_h (1 - p_h) over habitats, weighted by habitat sizes
        pq_bar_array = (n_h_array[:, None, None] * p_h_array * (1 - p_h_array)).sum(axis=0) / (H * n_bar)                                         # = p_bar_array * (1 - p_bar_array) - (H - 1) / H * s2_array        shape = (L, ntrl_all)
        a_array = n_bar / n_c * (s2_array - (pq_bar_array - h_bar_array / 4) / (n_bar - 1))                                                       # variance component among habitats                                 shape = (L, ntrl_all)
        b_array = n_bar / (n_bar - 1) * (pq_bar_array - (2 * n_bar - 1) / (4 * n_bar) * h_bar_array)                                              # variance component among individuals within habitats              shape = (L, ntrl_all)
        c_array = h_bar_array / 2                                                                                                                 # variance component within individuals                             shape = (L, ntrl_all)
        return np.stack([c_array, b_array, a_array]).sum(axis=2)                                                                                  # [c_array, b_array, a_array] summed over u, each locus             shape = (3, L)

    @staticmethod
    def _patch_ntrl_wc_average_sample_size_n_bar(n_h_array):
        ''' (H, ) individuals per habitat -> n_bar: average sample size '''
        H = len(n_h_array)                                                                                                                        # number of habitats                                                shape = ()
        return n_h_array.sum() / H                                                                                                                # n_bar: average sample size                                        shape = ()

    @staticmethod
    def _patch_ntrl_wc_effective_sample_size_n_c(n_h_array, n_bar):
        ''' (H, ) individuals per habitat, n_bar -> n_c: effective average sample size (= n_bar when habitats are equal) '''
        H = len(n_h_array)                                                                                                                        # number of habitats                                                shape = ()
        return (H * n_bar - (n_h_array ** 2).sum() / (H * n_bar)) / (H - 1)                                                                       # n_c: effective average sample size                                shape = ()

    @staticmethod
    def _patch_ntrl_wc_heterozygote_frequency_h_h_array(genotype_array_ls, ntrl_all):
        ''' H x (n, L, 2) genotypes, number of alleles -> (H, L, ntrl_all) h_h: proportion of individuals heterozygous for allele u in each habitat '''
        return np.array([((genotype_array[:, :, :, None] == np.arange(ntrl_all)).sum(axis=2) == 1).mean(axis=0) for genotype_array in genotype_array_ls])  # h_h_array: heterozygote proportion for each habitat and loci      shape = (H, L, ntrl_all)

    @staticmethod
    def _patch_ntrl_wc_average_allele_frequency_p_bar_array(p_h_array, n_h_array):
        ''' (H, L, ntrl_all) allele frequencies in each habitat, (H, ) individuals per habitat -> (L, ntrl_all) p_bar: allele frequencies weighted by habitat sizes '''
        return (n_h_array[:, None, None] * p_h_array).sum(axis=0) / n_h_array.sum()                                                               # p_bar_array: allele frequency weighted by habitat sizes           shape = (L, ntrl_all) Note: H * n_bar = n_h_array.sum() in math

    @staticmethod
    def _patch_ntrl_wc_allele_frequency_variance_s2_array(p_h_array, p_bar_array, n_h_array, n_bar):
        ''' (H, L, ntrl_all) allele frequencies in each habitat, (L, ntrl_all) p_bar, (H, ) individuals per habitat, n_bar -> (L, ntrl_all) s2: weighted variance of allele frequencies over habitats '''
        H = len(n_h_array)                                                                                                                        # number of habitats                                                shape = ()
        return (n_h_array[:, None, None] * (p_h_array - p_bar_array) ** 2).sum(axis=0) / ((H - 1) * n_bar)                                        # s2_array: weighted variance of allele frequencies over habitats   shape = (L, ntrl_all)

    @staticmethod
    def _patch_ntrl_wc_average_heterozygote_frequency_h_bar_array(h_h_array, n_h_array, n_bar):
        ''' (H, L, ntrl_all) heterozygote proportions in each habitat, (H, ) individuals per habitat, n_bar -> (L, ntrl_all) h_bar: heterozygote proportions weighted by habitat sizes '''
        H = len(n_h_array)                                                                                                                        # number of habitats                                                shape = ()
        return (n_h_array[:, None, None] * h_h_array).sum(axis=0) / (H * n_bar)                                                                   # h_bar_array: heterozygote proportion weighted by habitat sizes    shape = (L, ntrl_all)

    @staticmethod
    def _patch_ntrl_allele_num(freq_array):
        ''' (L, ntrl_all) habitat-averaged frequencies -> (L, ) number of alleles present in any habitat '''
        return (freq_array > 0).sum(axis=1)

    @staticmethod
    def _patch_ntrl_hab_allele_num(genotype_array_ls, ntrl_all):
        ''' H x (n, L, 2) genotypes -> (H, L) number of alleles present in each habitat '''
        return np.array([habitat_ntrl.hab_ntrl_statistics(genotype_array, ntrl_all, 'allele_num_array') for genotype_array in genotype_array_ls])