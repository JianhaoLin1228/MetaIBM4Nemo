# -*- coding: utf-8 -*-
import numpy as np

from typing import TYPE_CHECKING
if TYPE_CHECKING: from .habitat import habitat

class habitat_ntrl:
    ''' MIXIN ntrl methods into habitat (stateless): collect and summarise the genotypes of one species in one habitat (one deme);
        FROM Host: self.set['microsite_individuals'], self.species_category, self.offspring_pool / self.immigrant_pool / self.dormancy_pool '''

    def get_hab_ntrl_genotype_array(self: 'habitat', species_id, pool_name=('microsite_individuals', )):
        ''' INPUT: pool_name = any of 'microsite_individuals', 'offspring_pool', 'immigrant_pool', 'dormancy_pool'
            RETURN: np.ndarray int, shape (n, ntrl_loci, 2) -- column 0 = strand 0 (paternal), column 1 = strand 1 (maternal); None when the habitat holds no individual of species_id '''
        indi_ls = []
        for name in pool_name:
            if name == 'microsite_individuals': indi_ls += [self.set['microsite_individuals'][len_id][wid_id] for pos_ls in self.species_category.get(species_id, {}).values() for len_id, wid_id in pos_ls]
            else: indi_ls += [indi for indi in getattr(self, name) if indi.species_id == species_id]
        return np.stack([indi.get_trait_alleles('ntrl', 'get_allele') for indi in indi_ls]) if indi_ls else None
    
    @staticmethod
    def hab_ntrl_statistics(genotype_array, ntrl_all, statistic):
        ''' (n, L, 2) genotypes -> one habitat as one deme; 
        statistic = 'freq_array' / 'ho_array' / 'ho' / 'hs_array' / 'hs' / 'fis' (uncorrected) 
                    'hs_nei_array' / 'hs_nei' / 'fis_nei' (Nei & Chesser (1983) corrected)
                    'allele_num_array' / 'allnb' / 'fixloc' '''
        if genotype_array is None:            return np.nan                                    # no individual of this species: every statistic is nan
        
        if statistic in ('freq_array', 'hs_array', 'hs', 'hs_nei_array', 'hs_nei', 'allele_num_array', 'allnb', 'fixloc', 'fis', 'fis_nei'): freq_array = habitat_ntrl._hab_ntrl_allele_freq(genotype_array, ntrl_all)
        if statistic in ('ho_array', 'ho', 'hs_nei_array', 'hs_nei', 'fis', 'fis_nei'):                                                      ho_array = habitat_ntrl._hab_ntrl_observed_heterozygosity(genotype_array)
        if statistic in ('hs_array', 'hs', 'hs_nei_array', 'hs_nei', 'fis', 'fis_nei'):                                                      hs_array = habitat_ntrl._hab_ntrl_expected_heterozygosity(freq_array)
        if statistic in ('allele_num_array', 'allnb', 'fixloc'):                                                                             allele_num_array = habitat_ntrl._hab_ntrl_allele_num(freq_array)
        if statistic in ('hs_nei_array', 'hs_nei', 'fis_nei'):                                                                               hs_nei_array = habitat_ntrl._hab_ntrl_expected_heterozygosity_nei(hs_array, ho_array, genotype_array.shape[0])
        
        if statistic == 'freq_array':         return freq_array                                # --- each-locus allele frequencies, shape=(L, ntrl_all)
        elif statistic == 'ho_array':         return ho_array                                  # --- each-locus observed heterozygosity, shape=(L, )
        elif statistic == 'ho':               return ho_array.mean()                           # --- observed heterozygosity averaged over loci, shape=()
        elif statistic == 'hs_array':         return hs_array                                  # RAW each-locus expected heterozygosity, shape=(L, )
        elif statistic == 'hs':               return hs_array.mean()                           # RAW expected heterozygosity averaged over loci, shape=()
        elif statistic == 'fis':              return 1 - ho_array.mean() / hs_array.mean()     # RAW uncorrected fis = 1 - ho / hs, shape=(); nan when hs = 0
        
        elif statistic == 'hs_nei_array':     return hs_nei_array                              # NEI each-locus expected heterozygosity, Nei & Chesser (1983) corrected, shape=(L, )
        elif statistic == 'hs_nei':           return hs_nei_array.mean()                       # NEI corrected expected heterozygosity averaged over loci (hierfstat's per-pop Hs), shape=()
        elif statistic == 'fis_nei':          return 1 - ho_array.mean() / hs_nei_array.mean() # NEI corrected fis = 1 - ho / hs_nei, shape=(); nan when hs_nei = 0
        
        elif statistic == 'allele_num_array': return allele_num_array                          # --- each-locus allele number, shape=(L, )
        elif statistic == 'allnb':            return allele_num_array.mean()                   # --- allele number averaged over loci, shape=()
        elif statistic == 'fixloc':           return (allele_num_array == 1).sum()             # --- Nemo's fixloc: number of fixed loci (one allele left), shape=()
        else: raise ValueError(f"Unsupported ntrl statistic: {statistic}")

    @staticmethod
    def _hab_ntrl_allele_freq(genotype_array, ntrl_all):
        ''' (n, L, 2) genotypes -> (L, ntrl_all) allele frequencies '''
        individual_num, loci_num, _ = genotype_array.shape
        freq_array = np.zeros((loci_num, ntrl_all))
        for locus in range(loci_num):
            allele_copy_array = genotype_array[:, locus, :].ravel()                            # the 2n allele copies at this locus
            freq_array[locus] = np.bincount(allele_copy_array, minlength=ntrl_all) / (2 * individual_num)
        return freq_array

    @staticmethod
    def _hab_ntrl_observed_heterozygosity(genotype_array):
        ''' (n, L, 2) genotypes -> (L, ) Ho: share of heterozygous individuals '''
        is_heterozygote_array = (genotype_array[:, :, 0] != genotype_array[:, :, 1])  # (n, L) bool
        return is_heterozygote_array.mean(axis=0)

    @staticmethod
    def _hab_ntrl_expected_heterozygosity(freq_array):
        ''' (L, ntrl_all) frequencies -> (L, ) Hs = 1 - sum(p_a ** 2) '''
        return 1 - (freq_array ** 2).sum(axis=1)

    @staticmethod
    def _hab_ntrl_allele_num(freq_array):
        ''' (L, ntrl_all) frequencies -> (L, ) number of alleles present '''
        return (freq_array > 0).sum(axis=1)

    @staticmethod
    def _hab_ntrl_expected_heterozygosity_nei(hs_array, ho_array, individual_num):
        ''' (L, ) Hs, (L, ) Ho, n individuals -> (L, ) Nei & Chesser (1983) corrected Hs = n/(n-1) * (Hs - Ho/(2n)); nan when n = 1 '''
        return individual_num / np.float64(individual_num - 1) * (hs_array - ho_array / (2 * individual_num))



