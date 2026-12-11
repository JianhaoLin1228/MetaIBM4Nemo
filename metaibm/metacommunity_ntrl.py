# -*- coding: utf-8 -*-
import numpy as np

from .patch_ntrl import patch_ntrl

from typing import TYPE_CHECKING
if TYPE_CHECKING: from .metacommunity import metacommunity

class metacommunity_ntrl:
    ''' MIXIN ntrl methods into metacommunity (stateless): collect and summarise the genotypes of one species in every habitat of every patch (habitat in patch in metacommunity);
        FROM Host: self.set = {patch_name: patch} '''

    def get_meta_ntrl_genotype_arrays(self: 'metacommunity', species_id, pool_name=('microsite_individuals', )):
        ''' RETURN: {patch_name: {hab_name: np.ndarray (n, ntrl_loci, 2)}}; patches without species_id are left out ({} when none holds it) '''
        genotype_array_dir = {}
        for patch_name, patch_object in self.set.items():
            hab_genotype_array_dir = patch_object.get_patch_ntrl_genotype_arrays(species_id, pool_name)
            if hab_genotype_array_dir: genotype_array_dir[patch_name] = hab_genotype_array_dir
        return genotype_array_dir

    @staticmethod
    def meta_ntrl_statistics(genotype_array_dir, ntrl_all, statistic):
        ''' {patch_name: {hab_name: (n, L, 2)}} -> every patch_ntrl_statistics statistic, all habitats as demes; 
        Hierarchy:     statistic = 'hi' / 'hh' / 'hp' / 'hm' / 'f_ih' / 'f_ip' / 'f_im' / 'f_hp' / 'f_hm' / 'f_pm' (uncorrected)
        						               'hi_yang' / 'hh_yang' / 'hp_yang' / 'hm_yang' / 'f_ih_yang' / 'f_ip_yang' / 'f_im_yang' / 'f_hp_yang' / 'f_hm_yang' / 'f_pm_yang' (Yang (1998) variance components)
        						               'patch_allele_num_array' / 'allnbp' / 'fixlocp'
        Non-Hierarchy: statistic = 'freq_array' / 'ho_array' / 'ho' / 'hs_array' / 'hs' / 'ht_array' / 'ht' / 'fis' / 'fst' / 'fit' (uncorrected)
        						               'hs_nei_array' / 'hs_nei' / 'ht_nei_array' / 'ht_nei' / 'fis_nei' / 'fst_nei' / 'fit_nei' (Nei & Chesser (1983) corrected)
        						               'ho_wc_array' / 'ho_wc' / 'hs_wc_array' / 'hs_wc' / 'ht_wc_array' / 'ht_wc' / 'fis_wc' / 'fst_wc' / 'fit_wc' (Weir & Cockerham (1984) corrected)
        						               'allele_num_array' / 'allnb' / 'hab_allele_num_array' / 'allnbh' / 'fixloc' / 'fixloch'  '''
        if not genotype_array_dir:                  return np.nan                                              # no habitat holds this species: every statistic is nan
        
        hab_genotype_array_dir = {(patch_name, hab_name): genotype_array for patch_name, patch_genotype_array_dir in genotype_array_dir.items() for hab_name, genotype_array in patch_genotype_array_dir.items()}
        if statistic in ('hi', 'f_ih', 'f_ip', 'f_im'):                  hi = np.mean([patch_ntrl.patch_ntrl_statistics(patch_genotype_array_dir, ntrl_all, 'ho') for patch_genotype_array_dir in genotype_array_dir.values()])
        if statistic in ('hh', 'f_ih', 'f_hp', 'f_hm'):                  hh = np.mean([patch_ntrl.patch_ntrl_statistics(patch_genotype_array_dir, ntrl_all, 'hs') for patch_genotype_array_dir in genotype_array_dir.values()])
        if statistic in ('hp', 'f_ip', 'f_hp', 'f_pm'):                  hp = np.mean([patch_ntrl.patch_ntrl_statistics(patch_genotype_array_dir, ntrl_all, 'ht') for patch_genotype_array_dir in genotype_array_dir.values()])
        if statistic in ('hm', 'f_im', 'f_hm', 'f_pm'):                  hm = (1 - (np.mean([patch_ntrl.patch_ntrl_statistics(patch_genotype_array_dir, ntrl_all, 'freq_array') for patch_genotype_array_dir in genotype_array_dir.values()], axis=0) ** 2).sum(axis=1)).mean()
        if statistic in ('patch_allele_num_array', 'allnbp', 'fixlocp'): patch_allele_num_array = np.array([patch_ntrl.patch_ntrl_statistics(patch_genotype_array_dir, ntrl_all, 'allele_num_array') for patch_genotype_array_dir in genotype_array_dir.values()])
        if statistic in ('hi_yang', 'hh_yang', 'hp_yang', 'hm_yang', 'f_ih_yang', 'f_ip_yang', 'f_im_yang', 'f_hp_yang', 'f_hm_yang', 'f_pm_yang'): sigma_array = metacommunity_ntrl._meta_ntrl_variance_components(genotype_array_dir, ntrl_all)
        
        if statistic == 'hi':                       return hi                                               # AVOH            ---  observed heterozygosity averaged within patches, then over patches, shape=()
        elif statistic == 'hh':                     return hh                                               # AVOH            RAW  within-habitat expected heterozygosity: each patch's hs, averaged over patches, shape=()
        elif statistic == 'hp':                     return hp                                               # AVOP            RAW  within-patch expected heterozygosity: each patch's ht, averaged over patches, shape=()
        elif statistic == 'hm':                     return hm                                               # TOTAL           RAW  total expected heterozygosity from the allele frequencies averaged within patches, then over patches, shape=()
        elif statistic == 'f_ih':                   return 1 - hi / hh                                      # AVOH            RAW  individual relative to habitat: inbreeding within habitat, shape=()
        elif statistic == 'f_ip':                   return 1 - hi / hp                                      # AVOP            RAW  individual relative to patch: inbreeding + habitat divergence, shape=()
        elif statistic == 'f_im':                   return 1 - hi / hm                                      # TOTAL           RAW  individual relative to the metacommunity: inbreeding + habitat + patch divergence, shape=()
        elif statistic == 'f_hp':                   return 1 - hh / hp                                      # AVOH/AVOP       RAW  habitat relative to patch: habitat divergence within patch, shape=()
        elif statistic == 'f_hm':                   return 1 - hh / hm                                      # AVOH/TOTAL      RAW  habitat relative to the metacommunity: habitat divergence overall, shape=()
        elif statistic == 'f_pm':                   return 1 - hp / hm                                      # AVOP/TOTAL      RAW  patch relative to the metacommunity: patch divergence, shape=()
      
        elif statistic == 'hi_yang':                return sigma_array[0]                                   # WEIGHTED        YANG observed heterozygosity of all individuals pooled (within-individual component), shape=()
        elif statistic == 'hh_yang':                return sigma_array[:2].sum()                            # WEIGHTED        YANG within-habitat expected heterozygosity (individual + within-individual components), shape=()
        elif statistic == 'hp_yang':                return sigma_array[:3].sum()                            # WEIGHTED        YANG within-patch expected heterozygosity (habitat + individual + within-individual components), shape=()
        elif statistic == 'hm_yang':                return sigma_array.sum()                                # WEIGHTED        YANG total expected heterozygosity (sum of the four components), shape=()
        elif statistic == 'f_ih_yang':              return sigma_array[1] / sigma_array[:2].sum()           # WEIGHTED        YANG individual relative to habitat: inbreeding within habitat, shape=()
        elif statistic == 'f_ip_yang':              return sigma_array[1:3].sum() / sigma_array[:3].sum()   # WEIGHTED        YANG individual relative to patch: inbreeding + habitat divergence, shape=()
        elif statistic == 'f_im_yang':              return sigma_array[1:].sum() / sigma_array.sum()        # WEIGHTED        YANG individual relative to the metacommunity: inbreeding + habitat + patch divergence, shape=()
        elif statistic == 'f_hp_yang':              return sigma_array[2] / sigma_array[:3].sum()           # WEIGHTED        YANG habitat relative to patch: habitat divergence within patch, shape=()
        elif statistic == 'f_hm_yang':              return sigma_array[2:].sum() / sigma_array.sum()        # WEIGHTED        YANG habitat relative to the metacommunity: habitat divergence overall, shape=()
        elif statistic == 'f_pm_yang':              return sigma_array[3] / sigma_array.sum()               # WEIGHTED        YANG patch relative to the metacommunity: patch divergence, shape=()
      
        elif statistic == 'patch_allele_num_array': return patch_allele_num_array                           # EPATCH          ---  each-locus allele number within each patch (habitats pooled), shape=(P, L)
        elif statistic == 'allnbp':                 return patch_allele_num_array.mean()                    # AVOP            ---  allele number within patches, averaged over loci and patches (not Nemo's allnbp, which is allnbh), shape=()
        elif statistic == 'fixlocp':                return (patch_allele_num_array == 1).sum(axis=1).mean() # AVOP            ---  number of fixed loci per patch, averaged over patches (not Nemo's fixlocp, which is fixloch), shape=()
      
        else: return patch_ntrl.patch_ntrl_statistics(hab_genotype_array_dir, ntrl_all, statistic)          # regard metacommunity as total, habitats as demes (ignored patches): call any patch_ntrl_statistics statistic

    @staticmethod
    def _meta_ntrl_variance_components(genotype_array_dir, ntrl_all):
        ''' {patch_name: {hab_name: (n, L, 2)}} -> (4, ) Yang (1998) variance components of allele copies, individuals, habitats and patches, summed over alleles and averaged over loci (= hierfstat varcomp.glob); nan when a level has no replication '''
        genotype_array_ls = [genotype_array for patch_genotype_array_dir in genotype_array_dir.values() for genotype_array in patch_genotype_array_dir.values()]                      # genotype_array_ls: every habitat, patch by patch                          shape = H x (n, L, 2)
        hab_patch_index = np.repeat(np.arange(len(genotype_array_dir)), [len(patch_genotype_array_dir) for patch_genotype_array_dir in genotype_array_dir.values()])                  # p(h): patch index of each habitat                                         shape = (H, )
        
        ind_all_copy_num, hab_all_copy_num_array, patch_all_copy_num_array, total_all_copy_num = metacommunity_ntrl._meta_ntrl_level_all_copy_num(genotype_array_ls, hab_patch_index) # N_i; N_h_array; N_p_array; N                                              shape = (); (H, ); (P, ); ()
        df_array = metacommunity_ntrl._meta_ntrl_degrees_of_freedom(total_all_copy_num / ind_all_copy_num, len(hab_all_copy_num_array), len(genotype_array_dir))                      # DF_array = [I, I - H, H - P, P - 1], I = N / N_i                          shape = (4, )
        if (df_array == 0).any(): return np.full(4, np.nan)

        uncorrected_ss_array = metacommunity_ntrl._meta_ntrl_uncorrected_sums_of_squares(genotype_array_ls, ntrl_all, hab_patch_index)                                                # C_array: C_J_array, C_I_array, C_H_array, C_P_array, C_T_array            shape = (5, L, ntrl_all)
        ss_array = metacommunity_ntrl._meta_ntrl_sums_of_squares(uncorrected_ss_array)                                                                                                # SS_array: SS_J_array, SS_I_array, SS_H_array, SS_P_array                  shape = (4, L, ntrl_all)
        ms_array = metacommunity_ntrl._meta_ntrl_mean_squares(ss_array, df_array)                                                                                                     # MS_array: MS_J_array, MS_I_array, MS_H_array, MS_P_array                  shape = (4, L, ntrl_all)
        k_inverse_array = metacommunity_ntrl._meta_ntrl_mean_square_coefficients_inverse_matrix(genotype_array_ls, hab_patch_index, df_array)                                         # K^-1_array: rows sigma_array, columns MS_array                            shape = (4, 4)
        sigma_array = np.tensordot(k_inverse_array, ms_array, axes=([1], [0]))                                                                                                        # sigma_array: sigma_J_array, sigma_I_array, sigma_H_array, sigma_P_array   shape = (4, L, ntrl_all)
        return sigma_array.sum(axis=2).mean(axis=1)

    @staticmethod
    def _meta_ntrl_level_allele_count(genotype_array_ls, ntrl_all, hab_patch_index):
        ''' H x (n, L, 2) genotypes, number of alleles, (H, ) patch of each habitat -> S_i (H x (n, L, ntrl_all)), S_h (H, L, ntrl_all), S_p (P, L, ntrl_all), T (L, ntrl_all): copies of each allele in each individual, each habitat, each patch and in total '''
        ind_count_ls = [(genotype_array[:, :, :, None] == np.arange(ntrl_all)).sum(axis=2) for genotype_array in genotype_array_ls]                                                   # S_i_ls = sum_{j in i} y_j                                                 shape = H x (n, L, ntrl_all)
        hab_count_array = np.array([ind_count_array.sum(axis=0) for ind_count_array in ind_count_ls])                                                                                 # S_h_array = sum_{i in h} S_i                                              shape =     (H, L, ntrl_all)
        patch_count_array = np.array([hab_count_array[hab_patch_index == patch_id].sum(axis=0) for patch_id in range(hab_patch_index.max() + 1)])                                     # S_p_array = sum_{h in p} S_h                                              shape =     (P, L, ntrl_all)
        total_count = hab_count_array.sum(axis=0)                                                                                                                                     # T_array = sum_h S_h                                                       shape =        (L, ntrl_all)
        return ind_count_ls, hab_count_array, patch_count_array, total_count                                                                                                          # S_i_ls; S_h_array; S_p_array; T_array                                     shape = H x (n, L, ntrl_all); (H, L, ntrl_all); (P, L, ntrl_all); (L, ntrl_all)

    @staticmethod
    def _meta_ntrl_level_all_copy_num(genotype_array_ls, hab_patch_index):
        ''' H x (n, L, 2) genotypes, (H, ) patch of each habitat -> N_i (), N_h (H, ), N_p (P, ), N (): allele copies in each individual, each habitat, each patch and in total '''
        ind_all_copy_num = 2                                                                                                                                                          # N_i                                                                       shape = ()
        hab_all_copy_num_array = np.array([ind_all_copy_num * genotype_array.shape[0] for genotype_array in genotype_array_ls])                                                       # N_h_array = N_i n_h                                                       shape = (H, )
        patch_all_copy_num_array = np.bincount(hab_patch_index, weights=hab_all_copy_num_array)                                                                                       # N_p_array = sum_{h in p} N_h                                              shape = (P, )
        total_all_copy_num = hab_all_copy_num_array.sum()                                                                                                                             # N = sum_h N_h                                                             shape = ()
        return ind_all_copy_num, hab_all_copy_num_array, patch_all_copy_num_array, total_all_copy_num                                                                                 # N_i; N_h_array; N_p_array; N                                              shape = (); (H, ); (P, ); ()

    @staticmethod
    def _meta_ntrl_degrees_of_freedom(ind_num, hab_num, patch_num):
        ''' numbers of individuals, habitats, patches -> (4, ) DF_array: degrees of freedom of copies within individuals, individuals within habitats, habitats within patches, among patches '''
        return np.array([ind_num, ind_num - hab_num, hab_num - patch_num, patch_num - 1])                                                                                             # DF_array = [I, I - H, H - P, P - 1]                                       shape = (4, )

    @staticmethod
    def _meta_ntrl_uncorrected_sums_of_squares(genotype_array_ls, ntrl_all, hab_patch_index):
        ''' H x (n, L, 2) genotypes, number of alleles, (H, ) patch of each habitat -> C_array: (5, L, ntrl_all) C_J, C_I, C_H, C_P, C_T: sum of count ** 2 / size over the groups of each level '''
        ind_count_ls, hab_count_array, patch_count_array, total_count = metacommunity_ntrl._meta_ntrl_level_allele_count(genotype_array_ls, ntrl_all, hab_patch_index)                # S_i_ls; S_h_array; S_p_array; T_array                                     shape = H x (n, L, ntrl_all); (H, L, ntrl_all); (P, L, ntrl_all); (L, ntrl_all)
        ind_all_copy_num, hab_all_copy_num_array, patch_all_copy_num_array, total_all_copy_num = metacommunity_ntrl._meta_ntrl_level_all_copy_num(genotype_array_ls, hab_patch_index) # N_i; N_h_array; N_p_array; N                                              shape = (); (H, ); (P, ); ()

        uncorrected_ss_copy = total_count                                                                                                                                             # C_J_array = T_array                                                       shape =    (L, ntrl_all)
        uncorrected_ss_ind = sum((ind_count_array ** 2).sum(axis=0) for ind_count_array in ind_count_ls) / ind_all_copy_num                                                           # C_I_array = sum_i S_i_ls^2 / N_i                                          shape =    (L, ntrl_all)
        uncorrected_ss_hab = (hab_count_array ** 2 / hab_all_copy_num_array[:, None, None]).sum(axis=0)                                                                               # C_H_array = sum_h S_h_array^2 / N_h_array                                 shape =    (L, ntrl_all)
        uncorrected_ss_patch = (patch_count_array ** 2 / patch_all_copy_num_array[:, None, None]).sum(axis=0)                                                                         # C_P_array = sum_p S_p_array^2 / N_p_array                                 shape =    (L, ntrl_all)
        uncorrected_ss_total = total_count ** 2 / total_all_copy_num                                                                                                                  # C_T_array = T_array^2 / N                                                 shape =    (L, ntrl_all)
        return np.stack([uncorrected_ss_copy, uncorrected_ss_ind, uncorrected_ss_hab, uncorrected_ss_patch, uncorrected_ss_total])                                                    # C_array                                                                   shape = (5, L, ntrl_all)

    @staticmethod
    def _meta_ntrl_sums_of_squares(uncorrected_ss_array):
        ''' (5, L, ntrl_all) C_J, C_I, C_H, C_P, C_T -> SS_array (4, L, ntrl_all): SS_J, SS_I, SS_H, SS_P: differences of adjacent levels '''
        uncorrected_ss_copy, uncorrected_ss_ind, uncorrected_ss_hab, uncorrected_ss_patch, uncorrected_ss_total = uncorrected_ss_array
        ss_copy = uncorrected_ss_copy - uncorrected_ss_ind                                                                                                                            # SS_J_array = C_J_array - C_I_array                                        shape =    (L, ntrl_all)
        ss_ind = uncorrected_ss_ind - uncorrected_ss_hab                                                                                                                              # SS_I_array = C_I_array - C_H_array                                        shape =    (L, ntrl_all)
        ss_hab = uncorrected_ss_hab - uncorrected_ss_patch                                                                                                                            # SS_H_array = C_H_array - C_P_array                                        shape =    (L, ntrl_all)
        ss_patch = uncorrected_ss_patch - uncorrected_ss_total                                                                                                                        # SS_P_array = C_P_array - C_T_array                                        shape =    (L, ntrl_all)
        return np.stack([ss_copy, ss_ind, ss_hab, ss_patch])                                                                                                                          # SS_array                                                                  shape = (4, L, ntrl_all)

    @staticmethod
    def _meta_ntrl_mean_squares(ss_array, df_array):
        ''' (4, L, ntrl_all) sums of squares, (4, ) degrees of freedom -> MS_array (4, L, ntrl_all): np.stack([MS_J_array, MS_I_array, MS_H_array, MS_P_array])'''
        return ss_array / df_array[:, None, None]                                                                                                                                     # MS_array = SS_array / DF_array                                            shape = (4, L, ntrl_all)

    @staticmethod
    def _meta_ntrl_mean_square_coefficients(genotype_array_ls, hab_patch_index, df_array):
        ''' H x (n, L, 2) genotypes; (H, ) patch of each habitat; (4, ) degrees of freedom -> K Matrix (4, 4): Coefficient Matrix of expected mean squares, Kxy @ variance components '''
        ind_all_copy_num, hab_all_copy_num_array, patch_all_copy_num_array, total_all_copy_num = metacommunity_ntrl._meta_ntrl_level_all_copy_num(genotype_array_ls, hab_patch_index) # N_i (=2); N_h_array; N_p_array; N                                         shape = (); (H, ); (P, ); ()

        patch_square_over_total = (patch_all_copy_num_array ** 2).sum() / total_all_copy_num                                                                                          # sum_p N_p^2 / N                                                           shape = ()
        hab_square_over_total = (hab_all_copy_num_array ** 2).sum() / total_all_copy_num                                                                                              # sum_h N_h^2 / N                                                           shape = ()
        hab_square_over_patch = (hab_all_copy_num_array ** 2 / patch_all_copy_num_array[hab_patch_index]).sum()                                                                       # sum_h N_h^2 / N_p(h)                                                      shape = ()

        return np.array([[1, 0,                0,                                                             0],                                                              # within individuals: k_JJ
                         [1, ind_all_copy_num, 0,                                                             0],                                                              # among individuals within habitats: k_IJ, k_II
                         [1, ind_all_copy_num, (total_all_copy_num - hab_square_over_patch) / df_array[2],    0],                                                              # among habitats within patches: k_HJ, k_HI, k_HH
                         [1, ind_all_copy_num, (hab_square_over_patch - hab_square_over_total) / df_array[3], (total_all_copy_num - patch_square_over_total) / df_array[3]]])  # among patches: k_PJ, k_PI, k_PH, k_PP

    @staticmethod
    def _meta_ntrl_mean_square_coefficients_inverse_matrix(genotype_array_ls, hab_patch_index, df_array):
        ''' H x (n, L, 2) genotypes; (H, ) patch of each habitat; (4, ) degrees of freedom -> K^-1 (4, 4): inverse of K written out by hand, variance components = K^-1 @ MS '''
        k_array = metacommunity_ntrl._meta_ntrl_mean_square_coefficients(genotype_array_ls, hab_patch_index, df_array)                                                                # K                                                                         shape = (4, 4)

        k_copy_copy = k_array[0, 0]                                                                                                                                                   # k_JJ = N_j (=1)                                                           shape = ()
        k_ind_ind = k_array[1, 1]                                                                                                                                                     # k_II = N_i (=2)                                                           shape = ()
        k_hab_hab = k_array[2, 2]                                                                                                                                                     # k_HH                                                                      shape = ()
        k_patch_hab = k_array[3, 2]                                                                                                                                                   # k_PH                                                                      shape = ()
        k_patch_patch = k_array[3, 3]                                                                                                                                                 # k_PP                                                                      shape = ()

        return np.array([[1 / k_copy_copy, 0,                                                       0,                                          0],                   # sigma_J = MS_J / k_JJ
                         [-1 / k_ind_ind,  1 / k_ind_ind,                                           0,                                          0],                   # sigma_I = (MS_I - MS_J) / k_II
                         [0,               -1 / k_hab_hab,                                          1 / k_hab_hab,                              0],                   # sigma_H = (MS_H - MS_I) / k_HH
                         [0,               (k_patch_hab - k_hab_hab) / (k_hab_hab * k_patch_patch), -k_patch_hab / (k_hab_hab * k_patch_patch), 1 / k_patch_patch]])  # sigma_P = (MS_P - MS_I - k_PH sigma_H) / k_PP