# MetaIBM4Nemo neutral-marker (ntrl) F-statistics -- bilingual user manual

Reads the neutral-locus (ntrl) genotypes of one species' individuals in a simulation and computes heterozygosities, F-statistics and allele numbers. Requirement: the species' indfactory carries the ntrl trait (`trait_keys` contains `'ntrl'`). Formulas and derivations: `MATH-ntrl-F-statistics.md`.

## 1. Statistics at a glance

| Method | Observed | Raw | Nei & Chesser (1983) | Weir & Cockerham (1984) or Yang (1998) | Allele number & fixed loci |
|---|---|---|---|---|---|
| **Averaging** | **arithmetic mean** | **arithmetic mean** | **arithmetic mean** | **weighted mean** | **arithmetic mean** |
| `hab_ntrl_statistics` | `ho` | `hs` `fis` | `hs_nei` `fis_nei` | — | `allnb` `fixloc` |
| `patch_ntrl_statistics` | `ho` | `hs` `ht` `fis` `fst` `fit` | `hs_nei` `ht_nei` `fis_nei` `fst_nei` `fit_nei` | `ho_wc` `hs_wc` `ht_wc` `fis_wc` `fst_wc` `fit_wc` | `allnb` `allnbh` `fixloc` `fixloch` |
| `meta_ntrl_statistics` - Three Hierarchy | `hi` | `hh` `hp` `hm` `f_ih` `f_ip` `f_im` `f_hp` `f_hm` `f_pm` | — | `hi_yang` `hh_yang` `hp_yang` `hm_yang` `f_ih_yang` `f_ip_yang` `f_im_yang` `f_hp_yang` `f_hm_yang` `f_pm_yang` | `allnbp` `fixlocp` |
| `meta_ntrl_statistics` - Two Hierarchy | `ho` | `hs` `ht` `fis` `fst` `fit` | `hs_nei` `ht_nei` `fis_nei` `fst_nei` `fit_nei` | `ho_wc` `hs_wc` `ht_wc` `fis_wc` `fst_wc` `fit_wc` | `allnb` `allnbh` `fixloc` `fixloch` |

**How to get these values**: at every level, two steps: collect the genotypes, then compute a statistic.

| Level | 1. Collect genotypes → returns | 2. Compute a statistic |
| ------------- | ------------------------------------------------------------ | ------------------------------------------------------------ |
| habitat | `genotype_array` = `hab_obj.get_hab_ntrl_genotype_array(species_id, pool_name)` → one genotype array ($n_h$ × L × 2) | `hab_obj.hab_ntrl_statistics(genotype_array, ntrl_all, statistic)` |
| patch | `genotype_array_dir` = `patch_obj.get_patch_ntrl_genotype_arrays(species_id, pool_name)` → {habitat name: that habitat's genotype array}  H × ($n_h$ × L × 2) | `patch_obj.patch_ntrl_statistics(genotype_array_dir, ntrl_all, statistic)` |
| metacommunity | `genotype_array_dir` = `meta_obj.get_meta_ntrl_genotype_arrays(species_id, pool_name)` → {patch name: {habitat name: that habitat's genotype array}}  P × H × ($n_h$ × L × 2) | `meta_obj.meta_ntrl_statistics(genotype_array_dir, ntrl_all, statistic)` |

- `species_id`: the species name, e.g. `'sp1'`.

- `pool_name`: which individuals to take, a tuple of any of `'microsite_individuals'` (default), `'offspring_pool'`, `'immigrant_pool'`, `'dormancy_pool'`, e.g. `('microsite_individuals', 'offspring_pool')`.

- `ntrl_all`: the number of allelic states per locus K; it can be read from the species' indfactory: `int(factory.nemo_params_dict['ntrl_all'])` (the parameter table stores strings).

- `statistic`: the name (key) of a statistic in the table above; each call returns one value. Names with `_array` return one value per locus; names without _array return one number averaged over loci. See below for details.

- metacommunity: (1) a name from the Three-Hierarchy (Hierarchy) row computes hierarchically (habitats and patches distinguished); (2) a name from the Two-Hierarchy (or Non-Hierarchy) row ignores patches, with every habitat as a deme.

- When the species is absent, collection returns None (habitat) or {} (patch, metacommunity), and every statistic is nan.

## 2. Key concepts

- **Loci and alleles**: each individual has L neutral loci; each locus carries two allele copies (paternal and maternal), and each copy is one of K alleles (K = `ntrl_all`).
- **Subpopulation (deme)**: each habitat is a subpopulation. A patch is made of several habitats, a metacommunity of several patches.
- **Three heterozygosities**:
  - $H_o$ (observed heterozygosity): the share of individuals whose two copies differ;
  - $H_s$ (expected heterozygosity within subpopulations): the probability that two copies drawn at random within a habitat differ, i.e. the heterozygosity expected under random mating;
  - $H_t$ (total expected heterozygosity): assuming all habitats form one randomly mating population, the probability that two copies drawn at random from it differ.
- **F-statistics**: the proportion of heterozygosity lost from a lower level to a higher one, $F_{xy} = 1 - H_{x} / H_{y}$.
- **Name suffixes**:
  - with `_array`: one value per locus; without: one number averaged over loci;
  - no suffix: raw (uncorrected) value; `_nei`: Nei & Chesser (1983) correction; `_wc`: Weir & Cockerham (1984) correction; `_yang`: Yang (1998) correction (structure: individuals --> habitat --> patch --> metacommunity; the algorithm is equivalent to the R package `hierfstat`).
- **Two ways to compute a metacommunity**:
  - non-hierarchical (Non-Hierarchy): patches are ignored, every habitat is a subpopulation; structure: individuals --> habitat --> metacommunity
  - hierarchical (Hierarchy): habitats and patches are both distinguished; structure: individuals --> habitat --> patch --> metacommunity

One habitat:

```
individual (Ho) ──F_IS──> habitat (Hs)
```

A patch (its habitats as demes):

```
individual (Ho) ──F_IS──> habitat (Hs) ──F_ST──> patch (Ht)
       │                                              ▲
       └─────────────────────F_IT─────────────────────┘
```

A non-hierarchical metacommunity (patches ignored, every habitat as a deme):

```
individual (Ho) ──F_IS──> habitat (Hs) ──F_ST──> metacommunity (Ht)
       │                                                  ▲
       └───────────────────────F_IT───────────────────────┘
```

A hierarchical metacommunity:

```
                                 ┌──────────────────────F_HM──────────────────────┐
                                 │                                                ▼
individual (h_i) ──F_IH──> habitat (h_h) ──F_HP──> patch (h_p) ──F_PM──> metacommunity (h_m)
       │ │                                              ▲                         ▲
       │ └─────────────────────F_IP─────────────────────┘                         │
       └───────────────────────────────────F_IM───────────────────────────────────┘
```

## 3. Meaning of the common statistics

| Name | Meaning | How to interpret it |
|---|---|---|
| `ho` | observed heterozygosity $H_o$ | 0–1; the higher, the more genetic diversity within individuals |
| `hs` | expected heterozygosity within habitats $H_s$: assuming random mating within each habitat | 0–1; the higher, the more genetic diversity within habitats; drift lowers it, mutation and immigration raise it again |
| `ht` | total expected heterozygosity $H_t$: assuming all habitats form one randomly mating population | 0–1; always ≥ `hs`; the more the allele frequencies differ among habitats, the more it exceeds `hs` |
| `fis` | $F_{IS} = 1 - H_o / H_s$: inbreeding within habitats | > 0: too few heterozygotes (inbreeding, selfing); ≈ 0: random mating; < 0: too many heterozygotes (e.g. clonal reproduction) |
| `fst` | $F_{ST} = 1 - H_s / H_t$: differentiation among habitats | 0: no differentiation; 1: complete differentiation (each habitat fixed on its own); drift raises it, migration lowers it |
| `fit` | $F_{IT} = 1 - H_o / H_t$: overall inbreeding | inbreeding within subpopulations and differentiation among them combined: $1 - F_{IT} = (1 - F_{IS})(1 - F_{ST})$ |
| `allnb` | mean number of alleles per locus | more sensitive to rare alleles than heterozygosity; drops first after a bottleneck |
| `fixloc` | number of fixed loci: loci left with a single allele | reflects the accumulated drift |
| `allnbh`, `fixloch` | `allnb` and `fixloc` computed in each habitat, then averaged over habitats (Nemo's allnbp, fixlocp) | `allnbh` ≤ `allnb`, `fixloch` ≥ `fixloc`; the bigger the gap, the more the allele composition differs among habitats |
| `allnbp`, `fixlocp` | computed in each patch, then averaged over patches (hierarchical only; not Nemo's allnbp, fixlocp) | as above, comparing patches |

**Which correction**:

- no suffix (e.g. `fst`): computed directly from the sample frequencies; biased when there are few individuals;
- `_nei` (e.g. `fst_nei`): equal-weight average over habitats, corrected with the harmonic mean of habitat sizes; same as hierfstat `basic.stats`, and as Nemo `fstat` when all habitats have the same size;
- `_wc` (e.g. `fst_wc`): habitats weighted by their number of individuals; same as hierfstat `wc` and Nemo `fstWC`; use it when habitat sizes differ a lot;
- corrected values can be slightly below 0 (e.g. `fst_wc`, `fis_nei`): no differentiation or no inbreeding within sampling error; read them as 0.

**Hierarchical (metacommunity)**:

| Name | Meaning | How to interpret it |
|---|---|---|
| `hi` | individual-level heterozygosity: observed heterozygosity | as `ho`: 0–1; the higher, the more genetic diversity within individuals |
| `hh` | habitat-level heterozygosity: expected heterozygosity assuming random mating within each habitat | as `hs`: 0–1; the higher, the more genetic diversity within habitats; drift lowers it, mutation and immigration raise it again |
| `hp` | patch-level heterozygosity: expected heterozygosity assuming the habitats of a patch form one randomly mating population | ≥ `hh`; the more the habitats within a patch differ, the more it exceeds `hh` |
| `hm` | metacommunity-level heterozygosity: expected heterozygosity assuming all patches form one randomly mating population | ≥ `hp`; the more the patches differ, the more it exceeds `hp` |
| `f_ih` | $1 - h_i / h_h$: inbreeding within habitats | as `fis`: > 0: too few heterozygotes (inbreeding, selfing); ≈ 0: random mating; < 0: too many heterozygotes (e.g. clonal reproduction) |
| `f_hp` | $1 - h_h / h_p$: differentiation among habitats within patches | 0: no differentiation; 1: complete differentiation |
| `f_pm` | $1 - h_p / h_m$: differentiation among patches | 0: no differentiation; 1: complete differentiation |
| `f_hm` | $1 - h_h / h_m$: total differentiation among habitats (including among patches) | 0: no differentiation; 1: complete differentiation (each habitat fixed on its own); drift raises it, migration lowers it |
| `f_ip` | $1 - h_i / h_p$: inbreeding of individuals relative to the patch | inbreeding within habitats and differentiation among habitats within patches combined |
| `f_im` | $1 - h_i / h_m$: overall inbreeding | as `fit`: inbreeding within habitats and differentiation at every level combined: $1 - F_{IM} = (1 - F_{IH})(1 - F_{HP})(1 - F_{PM})$ |

The corrected versions carry the suffix `_yang` (e.g. `f_pm_yang`), with the same meaning and reading.

## 4. Interface

At every level, two steps: collect the genotypes, then compute a statistic.

| Level | 1. Collect genotypes → returns | 2. Compute a statistic |
|---|---|---|
| habitat | `genotype_array` = `hab_obj.get_hab_ntrl_genotype_array(species_id, pool_name)` → one genotype array (individuals × loci × 2) | `hab_obj.hab_ntrl_statistics(genotype_array, ntrl_all, statistic)` |
| patch | `genotype_array_dir` = `patch_obj.get_patch_ntrl_genotype_arrays(species_id, pool_name)` → {habitat name: that habitat's genotype array} | `patch_obj.patch_ntrl_statistics(genotype_array_dir, ntrl_all, statistic)` |
| metacommunity | `genotype_array_dir` = `meta_obj.get_meta_ntrl_genotype_arrays(species_id, pool_name)` → {patch name: {habitat name: that habitat's genotype array}} | `meta_obj.meta_ntrl_statistics(genotype_array_dir, ntrl_all, statistic)` |

- `species_id`: the species name, e.g. `'sp1'`.
- `pool_name`: which individuals to take, a tuple of any of `'microsite_individuals'` (default), `'offspring_pool'`, `'immigrant_pool'`, `'dormancy_pool'`, e.g. `('microsite_individuals', 'offspring_pool')`.
- `ntrl_all`: the number of allelic states per locus K, from the species' indfactory: `int(factory.nemo_params_dict['ntrl_all'])` (the parameter table stores strings).
- `statistic`: a name from the table in Section 1; each call returns one value; a misspelled name raises `ValueError`.
- When the species is absent, collection returns None (habitat) or {} (patch, metacommunity), and every statistic is nan.
- nan when a value cannot be computed: e.g. `_wc` with only one habitat, `_nei` and `_wc` with one individual per habitat, F when every locus has a single allele.

Example:

```python
ntrl_all = int(sp1_factory.nemo_params_dict['ntrl_all'])
genotype_array_dir = meta_obj.get_meta_ntrl_genotype_arrays('sp1')                    # {patch_name: {hab_name: genotype array}}
meta_obj.meta_ntrl_statistics(genotype_array_dir, ntrl_all, 'fst_wc')                  # all habitats as demes
meta_obj.meta_ntrl_statistics(genotype_array_dir, ntrl_all, 'f_pm_yang')               # among patches, hierarchical
patch_obj = meta_obj.set['patch0']
patch_obj.patch_ntrl_statistics(genotype_array_dir['patch0'], ntrl_all, 'fis_nei')     # habitats of patch0 as demes
hab_obj = patch_obj.set['h0']
hab_obj.hab_ntrl_statistics(genotype_array_dir['patch0']['h0'], ntrl_all, 'hs')        # one habitat
```

Recording during a simulation:

```python
fst_record = []
for time_step in range(time_step_num):
    ...                                                                                # one life cycle
    genotype_array_dir = meta_obj.get_meta_ntrl_genotype_arrays('sp1')
    fst_record.append(meta_obj.meta_ntrl_statistics(genotype_array_dir, ntrl_all, 'fst_wc'))
```

<br><br>

## Appendix: all statistics at each level

shape: L is the number of loci, K is `ntrl_all`, H is the number of habitats, P is the number of patches, `()` is one number.

**A1. habitat (`hab_ntrl_statistics`)**

| Statistic | Meaning | shape | labels |
|---|---|---|---|
| `freq_array` | frequency of each allele at each locus | (L, K) | -- |
| `ho_array` | observed heterozygosity at each locus | (L,) | -- |
| `ho` | observed heterozygosity, averaged over loci | () | -- |
| `hs_array` | expected heterozygosity at each locus | (L,) | RAW |
| `hs` | expected heterozygosity, averaged over loci | () | RAW |
| `fis` | `1 - ho / hs` | () | RAW |
| `hs_nei_array` | expected heterozygosity at each locus, Nei & Chesser corrected | (L,) | NEI |
| `hs_nei` | Nei & Chesser corrected expected heterozygosity, averaged over loci | () | NEI |
| `fis_nei` | `1 - ho / hs_nei` | () | NEI |
| `allele_num_array` | number of alleles at each locus | (L,) | -- |
| `allnb` | number of alleles, averaged over loci | () | -- |
| `fixloc` | number of fixed loci (a single allele left) | () | -- |

<small>labels: RAW = uncorrected; NEI = Nei & Chesser (1983) corrected; -- = no tag.</small>

**A2. patch (`patch_ntrl_statistics`, the patch's habitats as demes)**

| Statistic | Meaning | shape | labels |
|---|---|---|---|
| `freq_array` | frequency of each allele at each locus, averaged over habitats | (L, K) | AVOH |
| `ho_array` | observed heterozygosity at each locus, averaged over habitats | (L,) | AVOH |
| `ho` | observed heterozygosity, averaged over habitats and loci | () | AVOH |
| `hs_array` | within-habitat expected heterozygosity at each locus, averaged over habitats | (L,) | AVOH RAW |
| `hs` | within-habitat expected heterozygosity, averaged over habitats and loci | () | AVOH RAW |
| `ht_array` | total expected heterozygosity at each locus, from the habitat-averaged frequencies | (L,) | TOTAL RAW |
| `ht` | total expected heterozygosity, averaged over loci | () | TOTAL RAW |
| `fis` | `1 - ho / hs` | () | AVOH RAW |
| `fst` | `1 - hs / ht` | () | AVOH/TOTAL RAW |
| `fit` | `1 - ho / ht` | () | TOTAL RAW |
| `hs_nei_array` | within-habitat expected heterozygosity at each locus, Nei & Chesser corrected | (L,) | AVOH NEI |
| `hs_nei` | Nei & Chesser corrected within-habitat expected heterozygosity, averaged over loci | () | AVOH NEI |
| `ht_nei_array` | total expected heterozygosity at each locus, Nei & Chesser corrected | (L,) | TOTAL NEI |
| `ht_nei` | Nei & Chesser corrected total expected heterozygosity, averaged over loci | () | TOTAL NEI |
| `fis_nei` | `1 - ho / hs_nei` | () | AVOH NEI |
| `fst_nei` | `1 - hs_nei / ht_nei` | () | AVOH/TOTAL NEI |
| `fit_nei` | `1 - ho / ht_nei` | () | TOTAL NEI |
| `ho_wc_array` | observed heterozygosity at each locus, weighted by habitat sizes (WC84) | (L,) | WEIGHTED WC |
| `ho_wc` | weighted observed heterozygosity, averaged over loci | () | WEIGHTED WC |
| `hs_wc_array` | within-habitat expected heterozygosity at each locus (WC84) | (L,) | WEIGHTED WC |
| `hs_wc` | WC84 within-habitat expected heterozygosity, averaged over loci | () | WEIGHTED WC |
| `ht_wc_array` | total expected heterozygosity at each locus (WC84) | (L,) | WEIGHTED WC |
| `ht_wc` | WC84 total expected heterozygosity, averaged over loci | () | WEIGHTED WC |
| `fis_wc` | `1 - ho_wc / hs_wc` | () | WEIGHTED WC |
| `fst_wc` | `1 - hs_wc / ht_wc` | () | WEIGHTED WC |
| `fit_wc` | `1 - ho_wc / ht_wc` | () | WEIGHTED WC |
| `allele_num_array` | number of alleles at each locus, habitats pooled | (L,) | TOTAL |
| `allnb` | pooled number of alleles, averaged over loci | () | TOTAL |
| `hab_allele_num_array` | number of alleles at each locus within each habitat | (H, L) | EHAB |
| `allnbh` | number of alleles within habitats, averaged over loci and habitats | () | AVOH |
| `fixloc` | number of fixed loci, habitats pooled | () | TOTAL |
| `fixloch` | number of fixed loci within each habitat, averaged over habitats | () | AVOH |

<small>labels: AVOH = average over habitats; TOTAL = total level, the patch's habitats as one population; EHAB = each habitat, one row per habitat; WEIGHTED = weighted by numbers of individuals; RAW = uncorrected; NEI = Nei & Chesser (1983) corrected; WC = Weir & Cockerham (1984) corrected; X/Y = ratio of an X-level to a Y-level heterozygosity.</small>

**A3. hierarchical metacommunity (`meta_ntrl_statistics`, individual → habitat → patch → metacommunity)**

| Statistic | Meaning | shape | labels |
|---|---|---|---|
| `hi` | individual-level observed heterozygosity: each patch's `ho`, averaged over patches | () | AVOHOP |
| `hh` | habitat-level expected heterozygosity: each patch's `hs`, averaged over patches | () | AVOHOP RAW |
| `hp` | patch-level expected heterozygosity: each patch's `ht`, averaged over patches | () | AVOP RAW |
| `hm` | metacommunity-level expected heterozygosity: frequencies averaged over habitats within patches, then over patches | () | TOTAL RAW |
| `f_ih` | `1 - hi / hh` | () | AVOHOP RAW |
| `f_ip` | `1 - hi / hp` | () | AVOP RAW |
| `f_im` | `1 - hi / hm` | () | TOTAL RAW |
| `f_hp` | `1 - hh / hp` | () | AVOHOP/AVOP RAW |
| `f_hm` | `1 - hh / hm` | () | AVOHOP/TOTAL RAW |
| `f_pm` | `1 - hp / hm` | () | AVOP/TOTAL RAW |
| `hi_yang` | individual-level observed heterozygosity, Yang corrected | () | WEIGHTED YANG |
| `hh_yang` | habitat-level expected heterozygosity, Yang corrected | () | WEIGHTED YANG |
| `hp_yang` | patch-level expected heterozygosity, Yang corrected | () | WEIGHTED YANG |
| `hm_yang` | metacommunity-level expected heterozygosity, Yang corrected | () | WEIGHTED YANG |
| `f_ih_yang` | `1 - hi_yang / hh_yang` | () | WEIGHTED YANG |
| `f_ip_yang` | `1 - hi_yang / hp_yang` | () | WEIGHTED YANG |
| `f_im_yang` | `1 - hi_yang / hm_yang` | () | WEIGHTED YANG |
| `f_hp_yang` | `1 - hh_yang / hp_yang` | () | WEIGHTED YANG |
| `f_hm_yang` | `1 - hh_yang / hm_yang` | () | WEIGHTED YANG |
| `f_pm_yang` | `1 - hp_yang / hm_yang` | () | WEIGHTED YANG |
| `patch_allele_num_array` | number of alleles at each locus within each patch (habitats pooled) | (P, L) | EPATCH |
| `allnbp` | number of alleles within patches, averaged over loci and patches | () | AVOP |
| `fixlocp` | number of fixed loci within each patch, averaged over patches | () | AVOP |

<small>labels: AVOHOP = average over habitats within each patch, then over patches; AVOP = average over patches; TOTAL = total level, all patches as one population; EPATCH = each patch, one row per patch; WEIGHTED = weighted by numbers of individuals; RAW = uncorrected; YANG = Yang (1998) corrected; X/Y = ratio of an X-level to a Y-level heterozygosity.</small>

**A4. non-hierarchical metacommunity (`meta_ntrl_statistics`, patches ignored, every habitat as a deme; H is the number of all habitats)**

| Statistic | Meaning | shape | labels |
|---|---|---|---|
| `freq_array` | frequency of each allele at each locus, averaged over all habitats | (L, K) | AVOH |
| `ho_array` | observed heterozygosity at each locus, averaged over all habitats | (L,) | AVOH |
| `ho` | observed heterozygosity, averaged over all habitats and loci | () | AVOH |
| `hs_array` | within-habitat expected heterozygosity at each locus, averaged over all habitats | (L,) | AVOH RAW |
| `hs` | within-habitat expected heterozygosity, averaged over all habitats and loci | () | AVOH RAW |
| `ht_array` | total expected heterozygosity at each locus, from the frequencies averaged over all habitats | (L,) | TOTAL RAW |
| `ht` | total expected heterozygosity, averaged over loci | () | TOTAL RAW |
| `fis` | `1 - ho / hs` | () | AVOH RAW |
| `fst` | `1 - hs / ht` | () | AVOH/TOTAL RAW |
| `fit` | `1 - ho / ht` | () | TOTAL RAW |
| `hs_nei_array` | within-habitat expected heterozygosity at each locus, Nei & Chesser corrected | (L,) | AVOH NEI |
| `hs_nei` | Nei & Chesser corrected within-habitat expected heterozygosity, averaged over loci | () | AVOH NEI |
| `ht_nei_array` | total expected heterozygosity at each locus, Nei & Chesser corrected | (L,) | TOTAL NEI |
| `ht_nei` | Nei & Chesser corrected total expected heterozygosity, averaged over loci | () | TOTAL NEI |
| `fis_nei` | `1 - ho / hs_nei` | () | AVOH NEI |
| `fst_nei` | `1 - hs_nei / ht_nei` | () | AVOH/TOTAL NEI |
| `fit_nei` | `1 - ho / ht_nei` | () | TOTAL NEI |
| `ho_wc_array` | observed heterozygosity at each locus, weighted by habitat sizes (WC84) | (L,) | WEIGHTED WC |
| `ho_wc` | weighted observed heterozygosity, averaged over loci | () | WEIGHTED WC |
| `hs_wc_array` | within-habitat expected heterozygosity at each locus (WC84) | (L,) | WEIGHTED WC |
| `hs_wc` | WC84 within-habitat expected heterozygosity, averaged over loci | () | WEIGHTED WC |
| `ht_wc_array` | total expected heterozygosity at each locus (WC84) | (L,) | WEIGHTED WC |
| `ht_wc` | WC84 total expected heterozygosity, averaged over loci | () | WEIGHTED WC |
| `fis_wc` | `1 - ho_wc / hs_wc` | () | WEIGHTED WC |
| `fst_wc` | `1 - hs_wc / ht_wc` | () | WEIGHTED WC |
| `fit_wc` | `1 - ho_wc / ht_wc` | () | WEIGHTED WC |
| `allele_num_array` | number of alleles at each locus, all habitats pooled | (L,) | TOTAL |
| `allnb` | pooled number of alleles, averaged over loci | () | TOTAL |
| `hab_allele_num_array` | number of alleles at each locus within each habitat | (H, L) | EHAB |
| `allnbh` | number of alleles within habitats, averaged over loci and all habitats | () | AVOH |
| `fixloc` | number of fixed loci, all habitats pooled | () | TOTAL |
| `fixloch` | number of fixed loci within each habitat, averaged over all habitats | () | AVOH |

<small>labels: AVOH = average over habitats, all habitats of the metacommunity; TOTAL = total level, all habitats as one population; EHAB = each habitat, one row per habitat; WEIGHTED = weighted by numbers of individuals; RAW = uncorrected; NEI = Nei & Chesser (1983) corrected; WC = Weir & Cockerham (1984) corrected; X/Y = ratio of an X-level to a Y-level heterozygosity.</small>

<br><br><br>

---

---

<br><br><br>

# MetaIBM4Nemo 中性基因 F 统计量：用户手册 -- 中文版

从模拟中某个物种的个体读出中性位点（ntrl）的基因型，计算杂合度、F 统计量和等位基因数。前提：该物种的 indfactory 带 ntrl 性状（`trait_keys` 包含 `'ntrl'`）。公式和推导见 `MATH-ntrl-F-statistics.md`。

## 1. 统计量一览

| 方法 | Observed | Raw | Nei & Chesser (1983) | Weir & Cockerham (1984) or Yang (1998) | Allele number & fixed loci |
|---|---|---|---|---|---|
| **Averaging** | **arithmetic mean** | **arithmetic mean** | **arithmetic mean** | **weighted mean** | **arithmetic mean** |
| `hab_ntrl_statistics` | `ho` | `hs` `fis` | `hs_nei` `fis_nei` | — | `allnb` `fixloc` |
| `patch_ntrl_statistics` | `ho` | `hs` `ht` `fis` `fst` `fit` | `hs_nei` `ht_nei` `fis_nei` `fst_nei` `fit_nei` | `ho_wc` `hs_wc` `ht_wc` `fis_wc` `fst_wc` `fit_wc` | `allnb` `allnbh` `fixloc` `fixloch` |
| `meta_ntrl_statistics` - Three Hierarchy | `hi` | `hh` `hp` `hm` `f_ih` `f_ip` `f_im` `f_hp` `f_hm` `f_pm` | — | `hi_yang` `hh_yang` `hp_yang` `hm_yang` `f_ih_yang` `f_ip_yang` `f_im_yang` `f_hp_yang` `f_hm_yang` `f_pm_yang` | `allnbp` `fixlocp` |
| `meta_ntrl_statistics` - Two Hierarchy | `ho` | `hs` `ht` `fis` `fst` `fit` | `hs_nei` `ht_nei` `fis_nei` `fst_nei` `fit_nei` | `ho_wc` `hs_wc` `ht_wc` `fis_wc` `fst_wc` `fit_wc` | `allnb` `allnbh` `fixloc` `fixloch` |

**怎么取这些值**：每一层都是两步，先收集基因型，再算统计量。

| 层级          | 1. 收集基因型 → 返回                                         | 2. 计算统计量                                                |
| ------------- | ------------------------------------------------------------ | ------------------------------------------------------------ |
| habitat       | `genotype_array` = `hab_obj.get_hab_ntrl_genotype_array(species_id, pool_name)` → 一个基因型数组（$n_h$ × L × 2） | `hab_obj.hab_ntrl_statistics(genotype_array, ntrl_all, statistic)` |
| patch         | `genotype_array_dir` = `patch_obj.get_patch_ntrl_genotype_arrays(species_id, pool_name)` → {habitat 名: 该habitat基因型数组}  H ×（$n_h$ × L × 2） | `patch_obj.patch_ntrl_statistics(genotype_array_dir, ntrl_all, statistic)` |
| metacommunity | `genotype_array_dir` = `meta_obj.get_meta_ntrl_genotype_arrays(species_id, pool_name)` → {patch 名: {habitat 名: 该habitat基因型数组}}  P × H ×（$n_h$ × L × 2） | `meta_obj.meta_ntrl_statistics(genotype_array_dir, ntrl_all, statistic)` |

- `species_id`：物种名，如 `'sp1'`。

- `pool_name`：取哪些个体，是一个元组，可选 `'microsite_individuals'`（默认）、`'offspring_pool'`、`'immigrant_pool'`、`'dormancy_pool'`，如 `('microsite_individuals', 'offspring_pool')`。

- `ntrl_all`：每个位点的等位基因状态数 K，可取自该物种的 indfactory：`int(factory.nemo_params_dict['ntrl_all'])`（参数表里存的是字符串）。

- `statistic`：上表中统计量的名称（key），每次返回一个值（value）；带 `_array` 的返回每个位点的值，不带 _array 的返回对位点平均后的一个数。具体参考下文。

- metacommunity：（1）用 Three-Hierarchy （Hierarchy）行的名字时分层计算（区分 habitat 和 patch）；（2）用 Two-Hierarchy（或Non-Hierarchy） 行的名字时忽略 patch，所有 habitat 都作为 deme。

- 没有该物种时，收集结果为 None（habitat）或 {}（patch、metacommunity），统计量为 nan。

  

## 2. 必要的概念

- **位点与等位基因**：每个个体有 L 个中性位点，每个位点有两份等位基因拷贝（父源、母源），每份拷贝是 K 种等位基因中的一种（K = `ntrl_all`）。
- **亚种群（deme）**：每个 habitat 是一个亚种群。patch 由多个 habitat 组成，metacommunity 由多个 patch 组成。
- **三种杂合度**：
  - $H_o$（观察杂合度）：两份拷贝不同的个体所占比例；
  - $H_s$（亚种群内期望杂合度）：在一个 habitat 内随机抽两份拷贝，两者不同的概率，即随机交配时应有的杂合度；
  - $H_t$（总期望杂合度）：假设所有 habitat 合成一个随机交配的种群，从中随机抽两份拷贝，两者不同的概率。
- **F 统计量**：从下一层到上一层杂合度减少的比例，$F_{xy} = 1 - H_{x} / H_{y}$。
- **名字的后缀**：
  - 带 `_array`：每个位点一个值；不带：对位点平均后的一个数；
  - 不带后缀：原始值（未校正）；`_nei`：Nei & Chesser (1983) 校正；`_wc`：Weir & Cockerham (1984) 校正；`_yang`：Yang (1998) 校正（结构：individuals --> habitat --> patch --> metacommunity；算法等价于 R包：`hierfstat`）。
- **metacommunity 的两种算法**：
  - 不分层（Non-Hierarchy）：忽略 patch，所有 habitat 都作为亚种群；结构：individuals --> habitat --> metacommunity
  - 分层（Hierarchy）：同时区分 habitat 和 patch，结构：individuals --> habitat --> patch --> metacommunity

一个 habitat：

```
个体 (Ho) ──F_IS──> habitat (Hs)
```

patch（其中的 habitat 作为 deme）：

```
个体 (Ho) ──F_IS──> habitat (Hs) ──F_ST──> patch (Ht)
    │                                           ▲
    └───────────────────F_IT────────────────────┘
```

不分层的 metacommunity（忽略 patch，所有 habitat 作为 deme）：

```
个体 (Ho) ──F_IS──> habitat (Hs) ──F_ST──> metacommunity (Ht)
    │                                               ▲
    └─────────────────────F_IT──────────────────────┘
```

分层的 metacommunity：

```
                             ┌────────────────────F_HM──────────────────────┐
                             │                                              ▼
个体 (h_i) ──F_IH──> habitat (h_h) ──F_HP──> patch (h_p) ──F_PM──> metacommunity (h_m)
    │ │                                            ▲                        ▲
    │ └───────────────────F_IP─────────────────────┘                        │
    └─────────────────────────────────F_IM──────────────────────────────────┘
```

## 3. 常用统计量的含义

| 名字 | 含义 | 怎么解读 |
|---|---|---|
| `ho` | 观察杂合度 $H_o$ | 0–1；越高，个体内的遗传多样性越高 |
| `hs` | habitat 内期望杂合度 $H_s$：假设 habitat 内随机交配 | 0–1；越高，habitat 内的遗传多样性越高；漂变使它下降，突变和迁入使它回升 |
| `ht` | 总期望杂合度 $H_t$：假设所有 habitat 合成一个随机交配的种群 | 0–1；总是 ≥ `hs`，habitat 之间等位基因频率差得越多，比 `hs` 高得越多 |
| `fis` | $F_{IS} = 1 - H_o / H_s$：habitat 内的近交程度 | > 0：杂合子偏少（近交、自交）；≈ 0：随机交配；< 0：杂合子偏多（如克隆繁殖） |
| `fst` | $F_{ST} = 1 - H_s / H_t$：habitat 之间的分化 | 0：没有分化；1：完全分化（每个 habitat 各自固定）；漂变使它增大，迁移使它减小 |
| `fit` | $F_{IT} = 1 - H_o / H_t$：整体的近交程度 | 亚种群内近交和亚种群间分化的叠加：$1 - F_{IT} = (1 - F_{IS})(1 - F_{ST})$ |
| `allnb` | 平均每个位点有几种等位基因 | 对稀有等位基因比杂合度更敏感，种群瓶颈后先下降 |
| `fixloc` | 固定位点数：只剩一种等位基因的位点个数 | 反映漂变的累积 |
| `allnbh`、`fixloch` | 在每个 habitat 内各算一次 `allnb`、`fixloc`，再对 habitat 平均（即 Nemo 的 allnbp、fixlocp） | `allnbh` ≤ `allnb`、`fixloch` ≥ `fixloc`；差得越多，habitat 之间的等位基因组成差别越大 |
| `allnbp`、`fixlocp` | 在每个 patch 内各算一次，再对 patch 平均（仅分层；不是 Nemo 的 allnbp、fixlocp） | 同上，比较的是 patch 之间 |

**选哪种校正**：

- 不带后缀（如 `fst`）：直接由样本频率计算，个体少时有偏差；
- `_nei`（如 `fst_nei`）：habitat 之间等权平均，按调和平均个体数校正；与 hierfstat `basic.stats` 相同，habitat 个体数相同时与 Nemo `fstat` 相同；
- `_wc`（如 `fst_wc`）：habitat 之间按个体数加权；与 hierfstat `wc`、Nemo `fstWC` 相同；habitat 个体数差别大时用它；
- 校正后的值可能略小于 0（例如 `fst_wc`、`fis_nei`），表示抽样误差下没有分化或没有近交，按 0 解读。

**分层（metacommunity）**：

| 名字 | 含义 | 怎么解读 |
|---|---|---|
| `hi` | individual 层杂合度：观察杂合度 | 同 `ho`：0–1；越高，个体内的遗传多样性越高 |
| `hh` | habitat 层杂合度：假设 habitat 内随机交配的期望杂合度 | 同 `hs`：0–1；越高，habitat 内的遗传多样性越高；漂变使它下降，突变和迁入使它回升 |
| `hp` | patch 层杂合度：假设 patch 内的 habitat 合成一个随机交配的种群的期望杂合度 | ≥ `hh`；patch 内 habitat 之间差得越多，比 `hh` 高得越多 |
| `hm` | metacommunity 层杂合度：假设所有 patch 合成一个随机交配的种群的期望杂合度 | ≥ `hp`；patch 之间差得越多，比 `hp` 高得越多 |
| `f_ih` | $1 - h_i / h_h$：habitat 内的近交程度 | 同 `fis`：> 0：杂合子偏少（近交、自交）；≈ 0：随机交配；< 0：杂合子偏多（如克隆繁殖） |
| `f_hp` | $1 - h_h / h_p$：patch 内 habitat 之间的分化 | 0：没有分化；1：完全分化 |
| `f_pm` | $1 - h_p / h_m$：patch 之间的分化 | 0：没有分化；1：完全分化 |
| `f_hm` | $1 - h_h / h_m$：habitat 之间的总分化（含 patch 之间） | 0：没有分化；1：完全分化（每个 habitat 各自固定）；漂变使它增大，迁移使它减小 |
| `f_ip` | $1 - h_i / h_p$：个体相对 patch 的近交程度 | habitat 内近交和 patch 内 habitat 之间分化的叠加 |
| `f_im` | $1 - h_i / h_m$：整体的近交程度 | 同 `fit`：habitat 内近交和各层之间分化的叠加：$1 - F_{IM} = (1 - F_{IH})(1 - F_{HP})(1 - F_{PM})$ |

校正版加后缀 `_yang`（如 `f_pm_yang`），含义和读法相同。

## 4. 接口用法

每一层都是两步：先收集基因型，再算统计量。

| 层级 | 1. 收集基因型 → 返回 | 2. 计算统计量 |
|---|---|---|
| habitat | `genotype_array` = `hab_obj.get_hab_ntrl_genotype_array(species_id, pool_name)` → 一个基因型数组（个体 × 位点 × 2） | `hab_obj.hab_ntrl_statistics(genotype_array, ntrl_all, statistic)` |
| patch | `genotype_array_dir` = `patch_obj.get_patch_ntrl_genotype_arrays(species_id, pool_name)` → {habitat 名: 该 habitat 的基因型数组} | `patch_obj.patch_ntrl_statistics(genotype_array_dir, ntrl_all, statistic)` |
| metacommunity | `genotype_array_dir` = `meta_obj.get_meta_ntrl_genotype_arrays(species_id, pool_name)` → {patch 名: {habitat 名: 该 habitat 的基因型数组}} | `meta_obj.meta_ntrl_statistics(genotype_array_dir, ntrl_all, statistic)` |

- `species_id`：物种名，如 `'sp1'`。
- `pool_name`：取哪些个体，是一个元组，可选 `'microsite_individuals'`（默认）、`'offspring_pool'`、`'immigrant_pool'`、`'dormancy_pool'`，如 `('microsite_individuals', 'offspring_pool')`。
- `ntrl_all`：每个位点的等位基因状态数 K，取自该物种的 indfactory：`int(factory.nemo_params_dict['ntrl_all'])`（参数表里存的是字符串）。
- `statistic`：第 1 节表中的名字，每次调用返回一个值；名字写错会抛出 `ValueError`。
- 没有该物种时，收集结果为 None（habitat）或 {}（patch、metacommunity），统计量为 nan。
- 无法计算时返回 nan：例如只有一个 habitat 时的 `_wc`，每个 habitat 只有一个个体时的 `_nei` 和 `_wc`，所有位点都只有一种等位基因时的 F。

示例：

```python
ntrl_all = int(sp1_factory.nemo_params_dict['ntrl_all'])
genotype_array_dir = meta_obj.get_meta_ntrl_genotype_arrays('sp1')                    # {patch_name: {hab_name: genotype array}}
meta_obj.meta_ntrl_statistics(genotype_array_dir, ntrl_all, 'fst_wc')                  # all habitats as demes
meta_obj.meta_ntrl_statistics(genotype_array_dir, ntrl_all, 'f_pm_yang')               # among patches, hierarchical
patch_obj = meta_obj.set['patch0']
patch_obj.patch_ntrl_statistics(genotype_array_dir['patch0'], ntrl_all, 'fis_nei')     # habitats of patch0 as demes
hab_obj = patch_obj.set['h0']
hab_obj.hab_ntrl_statistics(genotype_array_dir['patch0']['h0'], ntrl_all, 'hs')        # one habitat
```

在模拟中逐步记录：

```python
fst_record = []
for time_step in range(time_step_num):
    ...                                                                                # one life cycle
    genotype_array_dir = meta_obj.get_meta_ntrl_genotype_arrays('sp1')
    fst_record.append(meta_obj.meta_ntrl_statistics(genotype_array_dir, ntrl_all, 'fst_wc'))
```

<br><br>

## 附录：各层全部统计量

shape：L 为位点数，K 为 `ntrl_all`，H 为 habitat 数，P 为 patch 数，`()` 为一个数。

**A1. habitat（`hab_ntrl_statistics`）**

| 统计量 | 含义 | shape | labels |
|---|---|---|---|
| `freq_array` | 每个位点各等位基因的频率 | (L, K) | -- |
| `ho_array` | 每个位点的观察杂合度 | (L,) | -- |
| `ho` | 观察杂合度，对位点平均 | () | -- |
| `hs_array` | 每个位点的期望杂合度 | (L,) | RAW |
| `hs` | 期望杂合度，对位点平均 | () | RAW |
| `fis` | `1 - ho / hs` | () | RAW |
| `hs_nei_array` | 每个位点的期望杂合度，Nei & Chesser 校正 | (L,) | NEI |
| `hs_nei` | Nei & Chesser 校正的期望杂合度，对位点平均 | () | NEI |
| `fis_nei` | `1 - ho / hs_nei` | () | NEI |
| `allele_num_array` | 每个位点的等位基因数 | (L,) | -- |
| `allnb` | 等位基因数，对位点平均 | () | -- |
| `fixloc` | 固定位点数（只剩一种等位基因） | () | -- |

<small>labels：RAW 未校正；NEI 经 Nei & Chesser (1983) 校正；-- 无标签。</small>

**A2. patch（`patch_ntrl_statistics`，patch 内的 habitat 作为 deme）**

| 统计量 | 含义 | shape | labels |
|---|---|---|---|
| `freq_array` | 每个位点各等位基因的频率，对 habitat 平均 | (L, K) | AVOH |
| `ho_array` | 每个位点的观察杂合度，对 habitat 平均 | (L,) | AVOH |
| `ho` | 观察杂合度，对 habitat 和位点平均 | () | AVOH |
| `hs_array` | 每个位点的 habitat 内期望杂合度，对 habitat 平均 | (L,) | AVOH RAW |
| `hs` | habitat 内期望杂合度，对 habitat 和位点平均 | () | AVOH RAW |
| `ht_array` | 每个位点的总期望杂合度，由对 habitat 平均的频率计算 | (L,) | TOTAL RAW |
| `ht` | 总期望杂合度，对位点平均 | () | TOTAL RAW |
| `fis` | `1 - ho / hs` | () | AVOH RAW |
| `fst` | `1 - hs / ht` | () | AVOH/TOTAL RAW |
| `fit` | `1 - ho / ht` | () | TOTAL RAW |
| `hs_nei_array` | 每个位点的 habitat 内期望杂合度，Nei & Chesser 校正 | (L,) | AVOH NEI |
| `hs_nei` | Nei & Chesser 校正的 habitat 内期望杂合度，对位点平均 | () | AVOH NEI |
| `ht_nei_array` | 每个位点的总期望杂合度，Nei & Chesser 校正 | (L,) | TOTAL NEI |
| `ht_nei` | Nei & Chesser 校正的总期望杂合度，对位点平均 | () | TOTAL NEI |
| `fis_nei` | `1 - ho / hs_nei` | () | AVOH NEI |
| `fst_nei` | `1 - hs_nei / ht_nei` | () | AVOH/TOTAL NEI |
| `fit_nei` | `1 - ho / ht_nei` | () | TOTAL NEI |
| `ho_wc_array` | 每个位点的观察杂合度，按 habitat 个体数加权（WC84） | (L,) | WEIGHTED WC |
| `ho_wc` | 加权观察杂合度，对位点平均 | () | WEIGHTED WC |
| `hs_wc_array` | 每个位点的 habitat 内期望杂合度（WC84） | (L,) | WEIGHTED WC |
| `hs_wc` | WC84 的 habitat 内期望杂合度，对位点平均 | () | WEIGHTED WC |
| `ht_wc_array` | 每个位点的总期望杂合度（WC84） | (L,) | WEIGHTED WC |
| `ht_wc` | WC84 的总期望杂合度，对位点平均 | () | WEIGHTED WC |
| `fis_wc` | `1 - ho_wc / hs_wc` | () | WEIGHTED WC |
| `fst_wc` | `1 - hs_wc / ht_wc` | () | WEIGHTED WC |
| `fit_wc` | `1 - ho_wc / ht_wc` | () | WEIGHTED WC |
| `allele_num_array` | 每个位点的等位基因数，所有 habitat 合并 | (L,) | TOTAL |
| `allnb` | 合并后的等位基因数，对位点平均 | () | TOTAL |
| `hab_allele_num_array` | 每个 habitat 内每个位点的等位基因数 | (H, L) | EHAB |
| `allnbh` | habitat 内等位基因数，对位点和 habitat 平均 | () | AVOH |
| `fixloc` | 固定位点数，所有 habitat 合并 | () | TOTAL |
| `fixloch` | 每个 habitat 内的固定位点数，对 habitat 平均 | () | AVOH |

<small>labels：AVOH（average over habitats）对 habitat 平均；TOTAL 总体层，patch 内的 habitat 合成一个种群；EHAB（each habitat）每个 habitat 一行；WEIGHTED 按个体数加权；RAW 未校正；NEI 经 Nei & Chesser (1983) 校正；WC 经 Weir & Cockerham (1984) 校正；X/Y 为 X 层与 Y 层杂合度之比。</small>

**A3. metacommunity 分层（`meta_ntrl_statistics`，individual → habitat → patch → metacommunity）**

| 统计量 | 含义 | shape | labels |
|---|---|---|---|
| `hi` | 个体层观察杂合度：每个 patch 的 `ho`，再对 patch 平均 | () | AVOHOP |
| `hh` | habitat 层期望杂合度：每个 patch 的 `hs`，再对 patch 平均 | () | AVOHOP RAW |
| `hp` | patch 层期望杂合度：每个 patch 的 `ht`，再对 patch 平均 | () | AVOP RAW |
| `hm` | metacommunity 层期望杂合度：频率先在 patch 内对 habitat 平均，再对 patch 平均 | () | TOTAL RAW |
| `f_ih` | `1 - hi / hh` | () | AVOHOP RAW |
| `f_ip` | `1 - hi / hp` | () | AVOP RAW |
| `f_im` | `1 - hi / hm` | () | TOTAL RAW |
| `f_hp` | `1 - hh / hp` | () | AVOHOP/AVOP RAW |
| `f_hm` | `1 - hh / hm` | () | AVOHOP/TOTAL RAW |
| `f_pm` | `1 - hp / hm` | () | AVOP/TOTAL RAW |
| `hi_yang` | 个体层观察杂合度，Yang 校正 | () | WEIGHTED YANG |
| `hh_yang` | habitat 层期望杂合度，Yang 校正 | () | WEIGHTED YANG |
| `hp_yang` | patch 层期望杂合度，Yang 校正 | () | WEIGHTED YANG |
| `hm_yang` | metacommunity 层期望杂合度，Yang 校正 | () | WEIGHTED YANG |
| `f_ih_yang` | `1 - hi_yang / hh_yang` | () | WEIGHTED YANG |
| `f_ip_yang` | `1 - hi_yang / hp_yang` | () | WEIGHTED YANG |
| `f_im_yang` | `1 - hi_yang / hm_yang` | () | WEIGHTED YANG |
| `f_hp_yang` | `1 - hh_yang / hp_yang` | () | WEIGHTED YANG |
| `f_hm_yang` | `1 - hh_yang / hm_yang` | () | WEIGHTED YANG |
| `f_pm_yang` | `1 - hp_yang / hm_yang` | () | WEIGHTED YANG |
| `patch_allele_num_array` | 每个 patch 内（habitat 合并）每个位点的等位基因数 | (P, L) | EPATCH |
| `allnbp` | patch 内等位基因数，对位点和 patch 平均 | () | AVOP |
| `fixlocp` | 每个 patch 内的固定位点数，对 patch 平均 | () | AVOP |

<small>labels：AVOHOP（average over habitats, then over patches）先在每个 patch 内对 habitat 平均，再对 patch 平均；AVOP（average over patches）对 patch 平均；TOTAL 总体层，所有 patch 合成一个种群；EPATCH（each patch）每个 patch 一行；WEIGHTED 按个体数加权；RAW 未校正；YANG 经 Yang (1998) 校正；X/Y 为 X 层与 Y 层杂合度之比。</small>

**A4. metacommunity 不分层（`meta_ntrl_statistics`，忽略 patch，所有 habitat 作为 deme；H 为全部 habitat 数）**

| 统计量 | 含义 | shape | labels |
|---|---|---|---|
| `freq_array` | 每个位点各等位基因的频率，对所有 habitat 平均 | (L, K) | AVOH |
| `ho_array` | 每个位点的观察杂合度，对所有 habitat 平均 | (L,) | AVOH |
| `ho` | 观察杂合度，对所有 habitat 和位点平均 | () | AVOH |
| `hs_array` | 每个位点的 habitat 内期望杂合度，对所有 habitat 平均 | (L,) | AVOH RAW |
| `hs` | habitat 内期望杂合度，对所有 habitat 和位点平均 | () | AVOH RAW |
| `ht_array` | 每个位点的总期望杂合度，由对所有 habitat 平均的频率计算 | (L,) | TOTAL RAW |
| `ht` | 总期望杂合度，对位点平均 | () | TOTAL RAW |
| `fis` | `1 - ho / hs` | () | AVOH RAW |
| `fst` | `1 - hs / ht` | () | AVOH/TOTAL RAW |
| `fit` | `1 - ho / ht` | () | TOTAL RAW |
| `hs_nei_array` | 每个位点的 habitat 内期望杂合度，Nei & Chesser 校正 | (L,) | AVOH NEI |
| `hs_nei` | Nei & Chesser 校正的 habitat 内期望杂合度，对位点平均 | () | AVOH NEI |
| `ht_nei_array` | 每个位点的总期望杂合度，Nei & Chesser 校正 | (L,) | TOTAL NEI |
| `ht_nei` | Nei & Chesser 校正的总期望杂合度，对位点平均 | () | TOTAL NEI |
| `fis_nei` | `1 - ho / hs_nei` | () | AVOH NEI |
| `fst_nei` | `1 - hs_nei / ht_nei` | () | AVOH/TOTAL NEI |
| `fit_nei` | `1 - ho / ht_nei` | () | TOTAL NEI |
| `ho_wc_array` | 每个位点的观察杂合度，按 habitat 个体数加权（WC84） | (L,) | WEIGHTED WC |
| `ho_wc` | 加权观察杂合度，对位点平均 | () | WEIGHTED WC |
| `hs_wc_array` | 每个位点的 habitat 内期望杂合度（WC84） | (L,) | WEIGHTED WC |
| `hs_wc` | WC84 的 habitat 内期望杂合度，对位点平均 | () | WEIGHTED WC |
| `ht_wc_array` | 每个位点的总期望杂合度（WC84） | (L,) | WEIGHTED WC |
| `ht_wc` | WC84 的总期望杂合度，对位点平均 | () | WEIGHTED WC |
| `fis_wc` | `1 - ho_wc / hs_wc` | () | WEIGHTED WC |
| `fst_wc` | `1 - hs_wc / ht_wc` | () | WEIGHTED WC |
| `fit_wc` | `1 - ho_wc / ht_wc` | () | WEIGHTED WC |
| `allele_num_array` | 每个位点的等位基因数，所有 habitat 合并 | (L,) | TOTAL |
| `allnb` | 合并后的等位基因数，对位点平均 | () | TOTAL |
| `hab_allele_num_array` | 每个 habitat 内每个位点的等位基因数 | (H, L) | EHAB |
| `allnbh` | habitat 内等位基因数，对位点和所有 habitat 平均 | () | AVOH |
| `fixloc` | 固定位点数，所有 habitat 合并 | () | TOTAL |
| `fixloch` | 每个 habitat 内的固定位点数，对所有 habitat 平均 | () | AVOH |

<small>labels：AVOH（average over habitats）对 metacommunity 中所有 habitat 平均；TOTAL 总体层，所有 habitat 合成一个种群；EHAB（each habitat）每个 habitat 一行；WEIGHTED 按个体数加权；RAW 未校正；NEI 经 Nei & Chesser (1983) 校正；WC 经 Weir & Cockerham (1984) 校正；X/Y 为 X 层与 Y 层杂合度之比。</small>
