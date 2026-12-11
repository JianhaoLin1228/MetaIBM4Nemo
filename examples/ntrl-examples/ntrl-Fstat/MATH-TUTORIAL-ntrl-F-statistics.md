# MetaIBM4Nemo neutral markers (ntrl): the mathematics of the F-statistics -- bilingual tutorial

## 1. Data

The sample is the individuals of one species at one moment: by default the individuals on the microsites of every habitat; individuals in the offspring, immigrant and dormancy pools can be added. A habitat without the species does not count as a subpopulation (deme).

Each individual has L neutral loci; each locus carries two allele copies (paternal and maternal), and each copy is one of K alleles. Every statistic below is computed from counts of these copies only.

| Symbol | Meaning |
|---|---|
| L | number of loci |
| K | number of allelic states per locus |
| a, u | an allele |
| $n_h$ | number of individuals in habitat h (n when there is only one habitat) |
| H | number of habitats |
| P | number of patches |
| I | total number of individuals in the whole landscape |

<span style="color:red">*<u>Sections 2–3 look at one locus only.</u>*</span>

## 2. Frequencies and heterozygosity

The **frequency** $p_a$ of allele a is its share of the 2n copies.

Genetic diversity is measured by heterozygosity, of two kinds:

- **Observed heterozygosity** $H_o$: the share of individuals whose two copies are different alleles.
- **Expected heterozygosity** $H_s = 1 - \sum_a p_a^2$: the probability that two copies drawn at random from the population differ ($\sum_a p_a^2$ is the probability that they are the same). It is the value $H_o$ takes under random mating.

$H_s$ falls with drift and recovers with mutation and immigration. The gap between $H_o$ and $H_s$ reflects the mating system, for example: (1) inbreeding and selfing push $H_o$ below $H_s$; (2) under long-term asexual reproduction $H_o$ is preserved and rises as mutations accumulate, while drift pushes $H_s$ down.

## 3. Levels and F-statistics

Several habitats make up a patch or a metacommunity. Taking each habitat as a deme gives one heterozygosity at each of three levels:

- individual level $H_o$: the observed heterozygosity of each habitat, averaged over habitats;
- habitat level $H_s$: assuming random mating, the expected heterozygosity within each habitat, averaged over habitats;
- pooled level $H_t$: assuming random mating, the expected heterozygosity of all habitats taken as one large population.

$H_t - H_s = \sum_a \mathrm{Var}(p_a) \ge 0$, where $\mathrm{Var}(p_a)$ is the variance of the frequency of allele a among habitats (the more the frequencies differ among habitats, the more $H_t$ exceeds $H_s$).

**$H_o / H_s$** is the observed heterozygosity as a share of the heterozygosity expected under random mating: (1) equal to 1: as many heterozygotes as under random mating; (2) below 1: too few heterozygotes, e.g. inbreeding or selfing; (3) above 1: too many heterozygotes, e.g. clonal reproduction.

An F-statistic is the proportion of heterozygosity lost from a lower level to a higher one, $F_{XY} = 1 - H_X / H_Y$:

- $F_{IS} = 1 - H_o / H_s$: **inbreeding within subpopulations**; how much lower the heterozygosity of individuals is than the expected heterozygosity of their subpopulation (within-habitat). Above 0: inbreeding or selfing; about 0: random mating; below 0: heterozygote excess (e.g. clonal reproduction).
- $F_{ST} = 1 - H_s / H_t$: **differentiation of allele frequencies among subpopulations**; how much lower the expected heterozygosity of the subpopulations is than that of the metapopulation (among-habitat). 0: no differentiation; 1: complete differentiation (each habitat fixed on its own); drift raises it, migration lowers it.
- $F_{IT} = 1 - H_o / H_t$: **inbreeding in the metapopulation (total inbreeding coefficient)**; how much lower the heterozygosity of individuals is than the expected heterozygosity of the metapopulation (total metapopulation). It combines inbreeding within subpopulations and differentiation among them, $1 - F_{IT} = (1 - F_{IS})(1 - F_{ST})$.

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

A hierarchical metacommunity (Section 7):

```
                                 ┌──────────────────────F_HM──────────────────────┐
                                 │                                                ▼
individual (h_i) ──F_IH──> habitat (h_h) ──F_HP──> patch (h_p) ──F_PM──> metacommunity (h_m)
       │ │                                              ▲                         ▲
       │ └─────────────────────F_IP─────────────────────┘                         │
       └───────────────────────────────────F_IM───────────────────────────────────┘
```

## 4. Averaging over loci and habitats

- **Over loci**: each of the L loci gets its own heterozygosity, and these are averaged. F divides the averaged heterozygosities, e.g. $F_{ST} = 1 - \sum_l H_{s,l} / \sum_l H_{t,l}$.
- **Over habitats**: each of the H habitats is computed on its own, then averaged with equal weights (whatever their sizes), e.g. $H_s$ is the mean of the H habitats' $H_s$. $H_t$ likewise: the frequencies $p_a$ of the H habitats are first averaged with equal weights into $\bar{p}_a$, then $1 - \sum_a \bar{p}_a^2$ (Nei & Chesser, 1983).
- **Over habitats**: the average can also be weighted, with each habitat's number of individuals as the raw weight, depending on the method (e.g., Weir & Cockerham, 1984; Yang, 1998).

$H_s$ and $H_t$ computed from a sample are biased; there are three corrections:

| Method | Observed | Raw | Nei & Chesser (1983) | Weir & Cockerham (1984) or Yang (1998) | Allele number & fixed loci |
|---|---|---|---|---|---|
| **Averaging** | **arithmetic mean** | **arithmetic mean** | **arithmetic mean** | **weighted mean** | **arithmetic mean** |
| `hab_ntrl_statistics` | `freq_array` `ho_array` `ho` | `hs_array` `hs` `fis` | `hs_nei_array` `hs_nei` `fis_nei` | — | `allele_num_array` `allnb` `fixloc` |
| `patch_ntrl_statistics` | `freq_array` `ho_array` `ho` | `hs_array` `hs` `ht_array` `ht` `fis` `fst` `fit` | `hs_nei_array` `hs_nei` `ht_nei_array` `ht_nei` `fis_nei` `fst_nei` `fit_nei` | `ho_wc_array` `ho_wc` `hs_wc_array` `hs_wc` `ht_wc_array` `ht_wc` `fis_wc` `fst_wc` `fit_wc` | `allele_num_array` `allnb` `hab_allele_num_array` `allnbh` `fixloc` `fixloch` |
| `meta_ntrl_statistics` - Hierarchy | `hi` | `hh` `hp` `hm` `f_ih` `f_ip` `f_im` `f_hp` `f_hm` `f_pm` | — | `hi_yang` `hh_yang` `hp_yang` `hm_yang` `f_ih_yang` `f_ip_yang` `f_im_yang` `f_hp_yang` `f_hm_yang` `f_pm_yang` | `patch_allele_num_array` `allnbp` `fixlocp` |
| `meta_ntrl_statistics` - Non-Hierarchy | `freq_array` `ho_array` `ho` | `hs_array` `hs` `ht_array` `ht` `fis` `fst` `fit` | `hs_nei_array` `hs_nei` `ht_nei_array` `ht_nei` `fis_nei` `fst_nei` `fit_nei` | `ho_wc_array` `ho_wc` `hs_wc_array` `hs_wc` `ht_wc_array` `ht_wc` `fis_wc` `fst_wc` `fit_wc` | `allele_num_array` `allnb` `hab_allele_num_array` `allnbh` `fixloc` `fixloch` |

**How to get these values**: at every level, two steps: collect the genotypes, then compute a statistic.

| Level | 1. Collect genotypes → returns | 2. Compute a statistic |
|---|---|---|
| habitat | `genotype_array` = `hab_obj.get_hab_ntrl_genotype_array(species_id, pool_name)` → one genotype array ($n_h$ × L × 2) | `hab_obj.hab_ntrl_statistics(genotype_array, ntrl_all, statistic)` |
| patch | `genotype_array_dir` = `patch_obj.get_patch_ntrl_genotype_arrays(species_id, pool_name)` → {habitat name: that habitat's genotype array} | `patch_obj.patch_ntrl_statistics(genotype_array_dir, ntrl_all, statistic)` |
| metacommunity | `genotype_array_dir` = `meta_obj.get_meta_ntrl_genotype_arrays(species_id, pool_name)` → {patch name: {habitat name: that habitat's genotype array}} | `meta_obj.meta_ntrl_statistics(genotype_array_dir, ntrl_all, statistic)` |

- `species_id`: the species name, e.g. `'sp1'`.
- `pool_name`: which individuals to take, a tuple of any of `'microsite_individuals'` (default), `'offspring_pool'`, `'immigrant_pool'`, `'dormancy_pool'`, e.g. `('microsite_individuals', 'offspring_pool')`.
- `ntrl_all`: the number of allelic states per locus K, from the species' indfactory: `int(factory.nemo_params_dict['ntrl_all'])` (the parameter table stores strings).
- `statistic`: the name (key) of a statistic in the table above; each call returns one value. Names with `_array` return one value per locus; names without _array return one number averaged over loci. See the user manual for details.
- metacommunity: a name from the Hierarchy row computes hierarchically (habitats and patches distinguished); a name from the Non-Hierarchy row ignores patches, with every habitat as a deme.
- When the species is absent, collection returns None (habitat) or {} (patch, metacommunity), and every statistic is nan.



## 5. Nei & Chesser (1983) correction

$H_o$ is a direct count: it has no bias and needs no correction.

Why $H_s$ and $H_t$ are biased: (1) they are computed from the sample frequencies $\hat{p}_a$, which fluctuate around the true frequencies $p_a$, and after squaring the fluctuations do not cancel; (2) the two copies in one individual are not independent. Uncorrected $H_s$ and $H_t$ are systematically too low, the more so the fewer the individuals, so the $H_o$ term is subtracted.

$$E\left[\sum_a \hat{p}_a^2\right] = \sum_a p_a^2 + \frac{1}{n}\left(H_s - \frac{H_o}{2}\right)$$

- One habitat: $\hat{H}_s = \frac{n}{n - 1}\left(H_s - \frac{H_o}{2n}\right)$;
- H habitats: the harmonic mean of the habitat sizes $\tilde{n} = H / \sum_h n_h^{-1}$ replaces n, and $H_s$, $H_o$ are equal-weight means over the H habitats:

  $$\hat{H}_s = \frac{\tilde{n}}{\tilde{n} - 1}\left(H_s - \frac{H_o}{2\tilde{n}}\right)$$

  $\bar{p}_a$ is the mean of H independent sample frequencies:

  $$\hat{H}_t = 1 - \sum_a \bar{p}_a^2 + \frac{1}{H^2}\sum_h \frac{1}{n_h}\left(\hat{H}_s - \frac{H_o}{2}\right) = H_t + \frac{\hat{H}_s}{\tilde{n}H} - \frac{H_o}{2\tilde{n}H}$$

With n = 1 or $\tilde{n} = 1$ the denominator is 0 and no correction is possible. Putting the corrected $\hat{H}_s$ and $\hat{H}_t$ into the formulas of Section 3 gives the corrected $F_{IS}$, $F_{ST}$, $F_{IT}$.

## 6. Weir & Cockerham (1984) correction: weighted by habitat size

The difference from Section 5: habitats are weighted by their number of individuals (larger habitats weigh more) instead of equally.

The notation follows Weir & Cockerham (1984); the paper's number of populations r is written here as the number of habitats H.

<span style="color:red">*<u>For each locus and each allele u</u>*</span>:

- $\tilde{p}_h$: the frequency of u in habitat h;
- $\tilde{h}_h$: the share of individuals in habitat h that are heterozygous for u (carry exactly one copy of u); a heterozygote counts as heterozygous for both of its alleles, so $\sum_u \tilde{h}_h = 2H_{o,h}$;
- mean sample size: $\bar{n} = \sum_h n_h / H$;
- effective mean sample size: $n_c = \frac{H\bar{n} - \sum_h n_h^2 / (H\bar{n})}{H - 1}$ ($n_c = \bar{n}$ when all habitats have the same size);
- weighted mean frequency: $\bar{p} = \sum_h n_h \tilde{p}_h / (H\bar{n})$;
- weighted variance of the frequencies: $s^2 = \sum_h n_h (\tilde{p}_h - \bar{p})^2 / ((H - 1)\bar{n})$;
- weighted mean heterozygote proportion: $\bar{h} = \sum_h n_h \tilde{h}_h / (H\bar{n})$.

The three components:

$$a = \frac{\bar{n}}{n_c}\left[s^2 - \frac{1}{\bar{n} - 1}\left(\bar{p}(1 - \bar{p}) - \frac{H - 1}{H}s^2 - \frac{\bar{h}}{4}\right)\right]$$

$$b = \frac{\bar{n}}{\bar{n} - 1}\left[\bar{p}(1 - \bar{p}) - \frac{H - 1}{H}s^2 - \frac{2\bar{n} - 1}{4\bar{n}}\bar{h}\right]$$

$$c = \frac{\bar{h}}{2}$$

a, b and c are variance components: score each copy as 1 (it is u) or 0 (it is not); the total variance of this 0/1 variable splits into three parts: a is the component among habitats, b among individuals within a habitat, c between the two copies within an individual.

In a and b, $\bar{p}(1 - \bar{p}) - \frac{H - 1}{H}s^2$ is the within-habitat variance (total variance − among-habitat variance); it equals the mean of each habitat's $\tilde{p}_h(1 - \tilde{p}_h)$ weighted by habitat size:

$$\bar{p}(1 - \bar{p}) - \frac{H - 1}{H}s^2 = \frac{1}{H\bar{n}}\sum_h n_h \tilde{p}_h(1 - \tilde{p}_h)$$

<span style="color:red">*<u>Finally sum over u, then average over loci</u>*</span> (as in Section 8):

- $c$: observed heterozygosity weighted by habitat size (equal to $H_o$ when all habitats have the same size);
- $b + c$: expected heterozygosity within habitats;
- $a + b + c$: total expected heterozygosity;
- $F_{IS} = b / (b + c)$ (f of WC84);
- $F_{ST} = a / (a + b + c)$ (θ of WC84);
- $F_{IT} = (a + b) / (a + b + c)$ (F of WC84).

With only one habitat ($H - 1 = 0$) or one individual per habitat ($\bar{n} - 1 = 0$) no correction is possible; when every locus has a single allele, a = b = c = 0 and F is 0/0, undefined.

## 7. Hierarchy: adding the patch level

The hierarchical mode distinguishes habitats and patches, four levels in all: individual ⊂ habitat ⊂ patch ⊂ metacommunity, each with a heterozygosity $h_i$, $h_h$, $h_p$, $h_m$. Between any two levels there is one F, $F_{XY} = 1 - h_x / h_y$, six in all: $F_{IH}$, $F_{IP}$, $F_{IM}$, $F_{HP}$, $F_{HM}$, $F_{PM}$.

They also combine multiplicatively, e.g. $1 - F_{IM} = (1 - F_{IH})(1 - F_{HP})(1 - F_{PM})$.

- **Uncorrected**: within each patch compute $H_o$, $H_s$, $H_t$ as in Section 3, then average over patches to get $h_i$, $h_h$, $h_p$; $h_m$ is computed from each patch's $\bar{p}_a$ averaged again over patches.
- **Corrected**: Sections 5 and 6 cover two levels only; with more levels, Yang's (1998) variance components $\sigma_J^2$, $\sigma_I^2$, $\sigma_H^2$, $\sigma_P^2$ (between the two copies within an individual, among individuals, among habitats, among patches; estimated as in Section 8):

| | Heterozygosity | Relative to habitat | Relative to patch | Relative to metacommunity |
|---|---|---|---|---|
| **individual** | $h_i = \sigma_J^2$ | $F_{IH} = \sigma_I^2 / h_h$ | $F_{IP} = (\sigma_I^2 + \sigma_H^2) / h_p$ | $F_{IM} = (\sigma_I^2 + \sigma_H^2 + \sigma_P^2) / h_m$ |
| **habitat** | $h_h = \sigma_J^2 + \sigma_I^2$ | | $F_{HP} = \sigma_H^2 / h_p$ | $F_{HM} = (\sigma_H^2 + \sigma_P^2) / h_m$ |
| **patch** | $h_p = \sigma_J^2 + \sigma_I^2 + \sigma_H^2$ | | | $F_{PM} = \sigma_P^2 / h_m$ |
| **metacommunity** | $h_m = \sigma_J^2 + \sigma_I^2 + \sigma_H^2 + \sigma_P^2$ | | | |

## 8. Yang (1998) variance components

First write heterozygosity as a variance. Take each allele copy as one observation and, for allele a, score $y = 1$ (the copy is a) or $y = 0$ (it is not). The variance of y is $p_a(1 - p_a)$, and summed over a it is exactly $\sum_a p_a(1 - p_a) = 1 - \sum_a p_a^2 = H_x$.

A nested analysis of variance splits this total variance into four components:

- $\sigma_J^2$: between the two copies within an individual;
- $\sigma_I^2$: among individuals within a habitat;
- $\sigma_H^2$: among habitats within a patch;
- $\sigma_P^2$: among patches.

The heterozygosity of a level is the sum of the components up to that level:

$h_i = \sigma_J^2$

$h_h = \sigma_J^2 + \sigma_I^2$

$h_p = \sigma_J^2 + \sigma_I^2 + \sigma_H^2$

$h_m = \sigma_J^2 + \sigma_I^2 + \sigma_H^2 + \sigma_P^2$

F is still $F_{XY} = 1 - h_x / h_y$.

**Estimating the components from the sample**: <span style="color:red">*<u>for each locus and each allele a</u>*</span>, score each copy as $y = 1$ (it is a) or $y = 0$ (it is not) and run a nested analysis of variance:

1. **Sums of squares**: first define the copy counts at each level (all for allele a):

   | Level | Copies of a | Total copies |
   | --- | --- | --- |
   | single allele copy j | $y_j$ (0 or 1) | $N_j = 1$ |
   | individual i | $S_i$ (0, 1 or 2) | $N_i = 2$ |
   | habitat h | $S_h$ | $N_h$ |
   | patch p | $S_p$ | $N_p$ |
   | metacommunity (the whole sample) | $T$ | $N = 2I$ |

   Each level gets one C: the sum over the level's groups of "(copies of a)² ÷ total copies of the group" (for each level: the uncorrected sum of squares of allele a):
   - $C_J = \sum_j y_j^2 / N_j = T$ (each copy is its own group, $y_j^2 / 1 = y_j$, which sums to T);
   - $C_I = \sum_i S_i^2 / N_i = \sum_i S_i^2 / 2$;
   - $C_H = \sum_h S_h^2 / N_h$;
   - $C_P = \sum_p S_p^2 / N_p$;
   - $C_T = T^2 / N$.

   The difference between the C of two adjacent levels is a sum of squares (for each level: the corrected sum of squares of allele a); **the four components of the total sum of squares: $SS = SS_J + SS_I + SS_H + SS_P$**:

   $SS_J = C_J - C_I$

   $SS_I = C_I - C_H$

   $SS_H = C_H - C_P$

   $SS_P = C_P - C_T$

2. **Mean squares**: mean square = sum of squares ÷ degrees of freedom; degrees of freedom = groups at this level − groups at the level above (2I copies, I individuals, H habitats, P patches):

   $MS_J = \frac{SS_J}{2I - I} = \frac{SS_J}{I}$ (2I copies − I individuals)

   $MS_I = \frac{SS_I}{I - H}$ (I individuals − H habitats)

   $MS_H = \frac{SS_H}{H - P}$ (H habitats − P patches)

   $MS_P = \frac{SS_P}{P - 1}$ (P patches − 1 whole)

3. **Solving for the components**: the expectation of each mean square mixes the components of its own level and of every level below (as a matrix, $E[\mathbf{MS}] = K\boldsymbol{\sigma}^2$ with K lower triangular):

   - $E[MS_J] = k_J\sigma_J^2 = \sigma_J^2$
   - $E[MS_I] = k_J\sigma_J^2 + k_I\sigma_I^2 = \sigma_J^2 + 2\sigma_I^2$
   - $E[MS_H] = k_J\sigma_J^2 + k_I\sigma_I^2 + k_{HH}\sigma_H^2$
   - $E[MS_P] = k_J\sigma_J^2 + k_I\sigma_I^2 + k_{PH}\sigma_H^2 + k_{PP}\sigma_P^2$

   $$
   \begin{bmatrix} E[MS_J] \\ E[MS_I] \\ E[MS_H] \\ E[MS_P] \end{bmatrix} = \begin{bmatrix} N_j & 0 & 0 & 0 \\ N_j & N_i & 0 & 0 \\ N_j & N_i & k_{HH} & 0 \\ N_j & N_i & k_{PH} & k_{PP} \end{bmatrix} \begin{bmatrix} \sigma_J^2 \\ \sigma_I^2 \\ \sigma_H^2 \\ \sigma_P^2 \end{bmatrix}
   $$

   k is the effective number of copies per group and depends only on the group sizes ($p(h)$ is the patch of habitat h):

   - $k_J = 1$ (each copy is its own group)
   - $k_I = 2$ (2 copies per individual)
   - $k_{HH} = \frac{N - \sum_h N_h^2 / N_{p(h)}}{H - P}$
   - $k_{PH} = \frac{\sum_h N_h^2 / N_{p(h)} - \sum_h N_h^2 / N}{P - 1}$
   - $k_{PP} = \frac{N - \sum_p N_p^2 / N}{P - 1}$

   With equal group sizes, $k_{HH} = k_{PH}$ = copies per habitat and $k_{PP}$ = copies per patch.

   **Solve from the bottom up**:

   $\sigma_J^2 = MS_J / k_J = MS_J$

   $\sigma_I^2 = (MS_I - MS_J) / k_I = (MS_I - MS_J) / 2$

   $\sigma_H^2 = (MS_H - MS_I) / k_{HH}$

   $\sigma_P^2 = (MS_P - MS_I - k_{PH}\sigma_H^2) / k_{PP}$

   $$
   \begin{bmatrix} \sigma_J^2 \\ \sigma_I^2 \\ \sigma_H^2 \\ \sigma_P^2 \end{bmatrix} = K^{-1} \begin{bmatrix} MS_J \\ MS_I \\ MS_H \\ MS_P \end{bmatrix} = \begin{bmatrix} 1 & 0 & 0 & 0 \\ -\frac{1}{2} & \frac{1}{2} & 0 & 0 \\ 0 & -\frac{1}{k_{HH}} & \frac{1}{k_{HH}} & 0 \\ 0 & \frac{k_{PH} - k_{HH}}{k_{HH} k_{PP}} & -\frac{k_{PH}}{k_{HH} k_{PP}} & \frac{1}{k_{PP}} \end{bmatrix} \begin{bmatrix} MS_J \\ MS_I \\ MS_H \\ MS_P \end{bmatrix}
   $$

   <span style="color:red">*<u>Finally sum over a, then average over loci.</u>*</span>

   - **Summing over a**: each allele a above gets its own set of components, which describe only the variance of the indicator y; heterozygosity $H = \sum_a p_a(1 - p_a)$ is exactly the sum of the y variances over all alleles, so summing each of the four components over a gives the decomposition of heterozygosity over the four levels ($h_i$ to $h_m$).
   - **Averaging over loci**: each locus is an independent replicate of the same process; the average gives the components "per locus", on the same footing as the uncorrected heterozygosities (also averaged over loci).
   - **F divides the averaged components**: average first, then divide, rather than computing one F per locus and averaging; loci of low polymorphism have small components and so little weight, and monomorphic loci (all components 0) never give 0/0. hierfstat `varcomp.glob` sums over loci and then divides; the number of loci L cancels between numerator and denominator, so F is the same.

The Yang correction: (1) solving from the expected mean squares removes the sampling fluctuation, so it is not mistaken for differences between levels; (2) if a level has no replication (0 degrees of freedom), its component cannot be estimated.

## 9. Allele number and fixed loci

The allele number is the number of distinct alleles present at a locus; a locus left with a single allele is a fixed locus. The allele number is more sensitive to rare alleles than heterozygosity and drops first after a bottleneck; the number of fixed loci reflects the accumulated drift.

- Pooled: count the alleles at each locus over all habitats together (using $\bar{p}_a$), then average over loci; the number of fixed loci is the number of loci left with one allele after pooling.
- Per habitat: count in each habitat separately, then average over loci and habitats; fixed loci are counted in each habitat separately, then averaged over habitats.
- Per patch (hierarchical mode only): count in each patch separately, then average over patches.

## 10. References

- Nei M. (1973) Analysis of gene diversity in subdivided populations. PNAS 70: 3321–3323.
- Nei M., Chesser R. K. (1983) Estimation of fixation indices and gene diversities. Annals of Human Genetics 47: 253–259.
- Weir B. S., Cockerham C. C. (1984) Estimating F-statistics for the analysis of population structure. Evolution 38: 1358–1370.
- Nei M. (1987) Molecular Evolutionary Genetics. Columbia University Press.
- Yang R.-C. (1998) Estimating hierarchical F-statistics. Evolution 52: 950–956.
- Goudet J. (2005) Hierfstat, a package for R to compute and test variance components and F-statistics. Molecular Ecology Notes 5: 184–186.

<br><br><br>

---

---

<br><br><br>

# MetaIBM4Nemo 中性基因（ntrl）F 统计量的数学原理 -- 中文版

## 1. 数据

样本是某一时刻一个物种的个体：默认取各 habitat 微位点上的个体，也可以加入 offspring、immigrant、dormancy pool 中的个体。没有该物种的 habitat 不算作亚种群（deme）。

每个个体有 L 个中性位点，每个位点有两份等位基因拷贝（父源、母源），每份拷贝是 K 种等位基因中的一种。下文所有统计量都只由这些拷贝的计数得到。

| 记号 | 含义 |
|---|---|
| L | 位点数 |
| K | 每个位点的等位基因状态数 |
| a、u | 某个等位基因的记号 |
| $n_h$ | habitat h 的个体数（只有一个 habitat 时记作 n） |
| H | habitat 数 |
| P | patch 数 |
| I | 全景观的个体总数 |

<span style="color:red">*<u>第 2–3 节先只看一个位点。</u>*</span>

## 2. 频率与杂合度

等位基因 a 的**频率** $p_a$ 是它在 2n 份拷贝中所占的比例。

遗传多样性用杂合度衡量，有两种：

- **观察杂合度** $H_o$：两份拷贝是不同等位基因的个体所占比例。
- **期望杂合度** $H_s = 1 - \sum_a p_a^2$：从种群里随机抽两份拷贝，两者不同的概率（$\sum_a p_a^2$ 是两份相同的概率）。它是随机交配时 $H_o$ 应有的值。

$H_s$ 随漂变下降，随突变和迁入回升。$H_o$ 与 $H_s$ 的差反映交配方式，例如：（1）近交、自交使 $H_o$ 低于 $H_s$；（2）无性繁殖长期使 $H_o$ 保留下来，并因突变积累而上升，$H_s$ 被漂变压低。

## 3. 层级与 F 统计量

多个 habitat 组成 patch 或 metacommunity。把每个 habitat 当作一个 deme，就能在三个层级上各算一个杂合度：

- 个体层 $H_o$：每个 habitat 的观察杂合度，再对 habitat 平均；
- habitat 层 $H_s$：假设随机交配，每个 habitat 内的期望杂合度，再对 habitat 平均；
- 合并层 $H_t$：假设随机交配，把所有 habitat 当成一个大种群，算这个大种群的期望杂合度。

$H_t - H_s = \sum_a \mathrm{Var}(p_a) \ge 0$，$\mathrm{Var}(p_a)$ 是等位基因 a 的频率在各 habitat 之间的方差（habitat 之间频率差得越多，$H_t$ 比 $H_s$ 高得越多）。

**$H_o / H_s$** 是「实际观察到的杂合度」占「随机交配预期杂合度」的比例：（1）等于 1：杂合子和随机交配时一样多；（2）小于 1：杂合子偏少，例如近交或自交；（3）大于 1：杂合子偏多，例如克隆繁殖。

F 统计量是从下一层到上一层杂合度减少的比例，$F_{XY} = 1 - H_X / H_Y$：

- $F_{IS} = 1 - H_o / H_s$：**亚种群内的近交程度**；个体的杂合度比亚种群的期望杂合度低多少（within-habitat）。大于 0 为近交或自交，约等于 0 为随机交配，小于 0 为杂合子过剩（如克隆繁殖）。
- $F_{ST} = 1 - H_s / H_t$：**亚种群之间等位基因频率的分化**；亚种群的期望杂合度比集合种群的期望杂合度低多少（among-habitat）。0 为没有分化，1 为完全分化（每个 habitat 各自固定）；漂变使它增大，迁移使它减小。
- $F_{IT} = 1 - H_o / H_t$：**集合种群的近交程度（总近交系数）**；个体的杂合度比集合种群的期望杂合度低多少（total metapopulation）。它是亚种群内近交和亚种群间分化两者的叠加，$1 - F_{IT} = (1 - F_{IS})(1 - F_{ST})$。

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

分层的 metacommunity（第 7 节）：

```
                             ┌────────────────────F_HM──────────────────────┐
                             │                                              ▼
个体 (h_i) ──F_IH──> habitat (h_h) ──F_HP──> patch (h_p) ──F_PM──> metacommunity (h_m)
    │ │                                            ▲                        ▲
    │ └───────────────────F_IP─────────────────────┘                        │
    └─────────────────────────────────F_IM──────────────────────────────────┘
```

## 4. 多个位点、多个 habitat 的平均

- **位点间**：L 个位点各算各的杂合度，再取平均。F 用平均后的杂合度相除，如 $F_{ST} = 1 - \sum_l H_{s,l} / \sum_l H_{t,l}$。
- **habitat 间**：H 个 habitat 各算各的，再等权平均（不论个体多少），如 $H_s$ 是 H 个 habitat 的 $H_s$ 的平均。$H_t$ 也一样：先把 H 个 habitat 的频率 $p_a$ 等权平均成 $\bar{p}_a$，再算 $1 - \sum_a \bar{p}_a^2$ （Nei & Chesser, 1983）。
- **habitat 间**：也可以加权平均，即每个habitat个体的数量作为原始权重，具体取决于算法（e.g., Weir & Cockerham, 1984; Yang, 1998）。

由样本算出的 $H_s$、$H_t$ 有偏差，有三种校正：

| 方法 | Observed | Raw | Nei & Chesser (1983) | Weir & Cockerham (1984) or Yang (1998) | Allele number & fixed loci |
|---|---|---|---|---|---|
| **Averaging** | **arithmetic mean** | **arithmetic mean** | **arithmetic mean** | **weighted mean** | **arithmetic mean** |
| `hab_ntrl_statistics` | `freq_array` `ho_array` `ho` | `hs_array` `hs` `fis` | `hs_nei_array` `hs_nei` `fis_nei` | — | `allele_num_array` `allnb` `fixloc` |
| `patch_ntrl_statistics` | `freq_array` `ho_array` `ho` | `hs_array` `hs` `ht_array` `ht` `fis` `fst` `fit` | `hs_nei_array` `hs_nei` `ht_nei_array` `ht_nei` `fis_nei` `fst_nei` `fit_nei` | `ho_wc_array` `ho_wc` `hs_wc_array` `hs_wc` `ht_wc_array` `ht_wc` `fis_wc` `fst_wc` `fit_wc` | `allele_num_array` `allnb` `hab_allele_num_array` `allnbh` `fixloc` `fixloch` |
| `meta_ntrl_statistics` - Hierarchy | `hi` | `hh` `hp` `hm` `f_ih` `f_ip` `f_im` `f_hp` `f_hm` `f_pm` | — | `hi_yang` `hh_yang` `hp_yang` `hm_yang` `f_ih_yang` `f_ip_yang` `f_im_yang` `f_hp_yang` `f_hm_yang` `f_pm_yang` | `patch_allele_num_array` `allnbp` `fixlocp` |
| `meta_ntrl_statistics` - Non-Hierarchy | `freq_array` `ho_array` `ho` | `hs_array` `hs` `ht_array` `ht` `fis` `fst` `fit` | `hs_nei_array` `hs_nei` `ht_nei_array` `ht_nei` `fis_nei` `fst_nei` `fit_nei` | `ho_wc_array` `ho_wc` `hs_wc_array` `hs_wc` `ht_wc_array` `ht_wc` `fis_wc` `fst_wc` `fit_wc` | `allele_num_array` `allnb` `hab_allele_num_array` `allnbh` `fixloc` `fixloch` |

**怎么取这些值**：每一层都是两步，先收集基因型，再算统计量。

| 层级 | 1. 收集基因型 → 返回 | 2. 计算统计量 |
|---|---|---|
| habitat | `genotype_array` = `hab_obj.get_hab_ntrl_genotype_array(species_id, pool_name)` → 一个基因型数组（$n_h$ × L × 2） | `hab_obj.hab_ntrl_statistics(genotype_array, ntrl_all, statistic)` |
| patch | `genotype_array_dir` = `patch_obj.get_patch_ntrl_genotype_arrays(species_id, pool_name)` → {habitat 名: 该habitat的基因型数组} | `patch_obj.patch_ntrl_statistics(genotype_array_dir, ntrl_all, statistic)` |
| metacommunity | `genotype_array_dir` = `meta_obj.get_meta_ntrl_genotype_arrays(species_id, pool_name)` → {patch 名: {habitat 名: 该habitat的基因型数组}} | `meta_obj.meta_ntrl_statistics(genotype_array_dir, ntrl_all, statistic)` |

- `species_id`：物种名，如 `'sp1'`。
- `pool_name`：取哪些个体，是一个元组，可选 `'microsite_individuals'`（默认）、`'offspring_pool'`、`'immigrant_pool'`、`'dormancy_pool'`，如 `('microsite_individuals', 'offspring_pool')`。
- `ntrl_all`：每个位点的等位基因状态数 K，取自该物种的 indfactory：`int(factory.nemo_params_dict['ntrl_all'])`（参数表里存的是字符串）。
- `statistic`：上表中统计量的名称（key），每次返回一个值（value）；带 `_array` 的返回每个位点的值，不带 _array 的返回对位点平均后的一个数。具体参考用户手册。
- metacommunity：用 Hierarchy 行的名字时分层计算（区分 habitat 和 patch）；用 Non-Hierarchy 行的名字时忽略 patch，所有 habitat 都作为 deme。
- 没有该物种时，收集结果为 None（habitat）或 {}（patch、metacommunity），统计量为 nan。



## 5. Nei & Chesser (1983) 校正

$H_o$ 是直接计数，没有偏差，不需要校正。

$H_s$、$H_t$ 产生偏差的原因：（1）由样本频率 $\hat{p}_a$ 算出，$\hat{p}_a$ 围绕真实频率 $p_a$ 波动，平方以后波动不会抵消；（2）同一个体的两份拷贝并不独立。未校正的 $H_s$、$H_t$ 系统偏低，个体越少偏得越多，因此要减去 $H_o$ 项。

$$E\left[\sum_a \hat{p}_a^2\right] = \sum_a p_a^2 + \frac{1}{n}\left(H_s - \frac{H_o}{2}\right)$$

- 一个 habitat：$\hat{H}_s = \frac{n}{n - 1}\left(H_s - \frac{H_o}{2n}\right)$；
- H 个 habitat：用每个 habitat 个体数的调和平均 $\tilde{n} = H / \sum_h n_h^{-1}$ 代替 n，$H_s$、$H_o$ 为 H 个 habitat 的等权平均：

  $$\hat{H}_s = \frac{\tilde{n}}{\tilde{n} - 1}\left(H_s - \frac{H_o}{2\tilde{n}}\right)$$

  $\bar{p}_a$ 是 H 个独立样本频率的平均：

  $$\hat{H}_t = 1 - \sum_a \bar{p}_a^2 + \frac{1}{H^2}\sum_h \frac{1}{n_h}\left(\hat{H}_s - \frac{H_o}{2}\right) = H_t + \frac{\hat{H}_s}{\tilde{n}H} - \frac{H_o}{2\tilde{n}H}$$

n = 1 或 $\tilde{n} = 1$ 时分母为 0，无法校正。校正后的 $\hat{H}_s$、$\hat{H}_t$ 代入第 3 节的公式，得到校正后的 $F_{IS}$、$F_{ST}$、$F_{IT}$。

## 6. Weir & Cockerham (1984) 校正：按个体数加权

和第 5 节的区别：habitat 按个体数加权（个体多的 habitat 权重大），而不是等权平均。

记号沿用 Weir & Cockerham (1984)，原文的群体数 r 在这里记作 habitat 数 H。

<span style="color:red">*<u>对每个位点、每个等位基因 u</u>*</span>：

- $\tilde{p}_h$：u 在 habitat h 中的频率；
- $\tilde{h}_h$：habitat h 中对 u 杂合（只带一份 u）的个体所占比例；一个杂合子对它带的两个等位基因都算杂合，所以 $\sum_u \tilde{h}_h = 2H_{o,h}$；
- 平均个体数：$\bar{n} = \sum_h n_h / H$；
- 有效平均个体数：$n_c = \frac{H\bar{n} - \sum_h n_h^2 / (H\bar{n})}{H - 1}$（各 habitat 个体数相同时 $n_c = \bar{n}$）；
- 加权平均频率：$\bar{p} = \sum_h n_h \tilde{p}_h / (H\bar{n})$；
- 频率的加权方差：$s^2 = \sum_h n_h (\tilde{p}_h - \bar{p})^2 / ((H - 1)\bar{n})$；
- 加权平均杂合子比例：$\bar{h} = \sum_h n_h \tilde{h}_h / (H\bar{n})$。

三个分量：

$$a = \frac{\bar{n}}{n_c}\left[s^2 - \frac{1}{\bar{n} - 1}\left(\bar{p}(1 - \bar{p}) - \frac{H - 1}{H}s^2 - \frac{\bar{h}}{4}\right)\right]$$

$$b = \frac{\bar{n}}{\bar{n} - 1}\left[\bar{p}(1 - \bar{p}) - \frac{H - 1}{H}s^2 - \frac{2\bar{n} - 1}{4\bar{n}}\bar{h}\right]$$

$$c = \frac{\bar{h}}{2}$$

a、b、c 是方差分量：把每份拷贝记为 1（是 u）或 0（不是 u），这个 0/1 变量的总方差拆成三部分，a 是 habitat 之间的方差分量，b 是同一 habitat 内个体之间的方差分量，c 是同一个体的两份拷贝之间的方差分量。

a、b 中的 $\bar{p}(1 - \bar{p}) - \frac{H - 1}{H}s^2$ 是 habitat 内方差（总方差 − habitat 间方差），等于各 habitat 的 $\tilde{p}_h(1 - \tilde{p}_h)$ 按个体数加权的平均：

$$\bar{p}(1 - \bar{p}) - \frac{H - 1}{H}s^2 = \frac{1}{H\bar{n}}\sum_h n_h \tilde{p}_h(1 - \tilde{p}_h)$$

<span style="color:red">*<u>最后对 u 求和，再对位点平均</u>*</span>（同第 8 节）：

- $c$：按个体数加权的观察杂合度（各 habitat 个体数相同时等于 $H_o$）；
- $b + c$：habitat 内的期望杂合度；
- $a + b + c$：总期望杂合度；
- $F_{IS} = b / (b + c)$（WC84 的 f）；
- $F_{ST} = a / (a + b + c)$（WC84 的 θ）；
- $F_{IT} = (a + b) / (a + b + c)$（WC84 的 F）。

只有一个 habitat（$H - 1 = 0$）或每个 habitat 只有一个个体（$\bar{n} - 1 = 0$）时无法校正；所有位点都只有一种等位基因时 a = b = c = 0，F 为 0/0，无定义。

## 7. 分层：再加一层 patch

分层模式同时区分 habitat 和 patch，共四层：individual ⊂ habitat ⊂ patch ⊂ metacommunity，各有一个杂合度 $h_i$、$h_h$、$h_p$、$h_m$。任意两层之间有一个 F，$F_{XY} = 1 - h_x / h_y$，共 6 个：$F_{IH}$、$F_{IP}$、$F_{IM}$、$F_{HP}$、$F_{HM}$、$F_{PM}$。

它们同样相乘叠加，如 $1 - F_{IM} = (1 - F_{IH})(1 - F_{HP})(1 - F_{PM})$。

- **未校正**：在每个 patch 内按第 3 节算出 $H_o$、$H_s$、$H_t$，再对 patch 平均，得到 $h_i$、$h_h$、$h_p$；$h_m$ 用各 patch 的 $\bar{p}_a$ 再对 patch 平均后的频率计算。
- **校正**：第 5、6 节只适用于两层；多层用 Yang (1998) 的方差分量 $\sigma_J^2$、$\sigma_I^2$、$\sigma_H^2$、$\sigma_P^2$（个体内两份拷贝之间、个体之间、habitat 之间、patch 之间，估计方法见第 8 节）：

| | 杂合度 | 相对 habitat | 相对 patch | 相对 metacommunity |
|---|---|---|---|---|
| **individual** | $h_i = \sigma_J^2$ | $F_{IH} = \sigma_I^2 / h_h$ | $F_{IP} = (\sigma_I^2 + \sigma_H^2) / h_p$ | $F_{IM} = (\sigma_I^2 + \sigma_H^2 + \sigma_P^2) / h_m$ |
| **habitat** | $h_h = \sigma_J^2 + \sigma_I^2$ | | $F_{HP} = \sigma_H^2 / h_p$ | $F_{HM} = (\sigma_H^2 + \sigma_P^2) / h_m$ |
| **patch** | $h_p = \sigma_J^2 + \sigma_I^2 + \sigma_H^2$ | | | $F_{PM} = \sigma_P^2 / h_m$ |
| **metacommunity** | $h_m = \sigma_J^2 + \sigma_I^2 + \sigma_H^2 + \sigma_P^2$ | | | |

## 8. Yang (1998) 方差分量

先把杂合度写成方差。把每份等位基因拷贝看作一次观测，对等位基因 a 记 $y = 1$（拷贝是 a）或 $y = 0$（不是 a）。y 的方差是 $p_a(1 - p_a)$，对 a 求和正好是 $\sum_a p_a(1 - p_a) = 1 - \sum_a p_a^2 = H_x$。

嵌套方差分析把这个总方差拆成四个分量：

- $\sigma_J^2$：同一个体的两份拷贝之间；
- $\sigma_I^2$：同一 habitat 内个体之间；
- $\sigma_H^2$：同一 patch 内 habitat 之间；
- $\sigma_P^2$：patch 之间。

某一层的杂合度就是这一层以内的分量之和：

$h_i = \sigma_J^2$

$h_h = \sigma_J^2 + \sigma_I^2$

$h_p = \sigma_J^2 + \sigma_I^2 + \sigma_H^2$

$h_m = \sigma_J^2 + \sigma_I^2 + \sigma_H^2 + \sigma_P^2$

F 仍是 $F_{XY} = 1 - h_x / h_y$。

**分量由样本估计**：<span style="color:red">*<u>对每个位点、每个等位基因 a</u>*</span>，把每份拷贝记为 $y = 1$（是 a）或 $y = 0$（不是 a），做嵌套方差分析：

1. **平方和**：先定义各层的拷贝数（都针对等位基因 a）：

   | 层级 | a 的拷贝数 | 拷贝总数 |
   | --- | --- | --- |
   | 单份等位基因拷贝 j | $y_j$（0 或 1） | $N_j = 1$ |
   | 个体 i | $S_i$（0、1 或 2） | $N_i = 2$ |
   | habitat h | $S_h$ | $N_h$ |
   | patch p | $S_p$ | $N_p$ |
   | metacommunity（全部样本） | $T$ | $N = 2I$ |

   每一层算一个 C：把该层每个组的「a 的拷贝数的平方 ÷ 该组拷贝总数」加起来（每一层：等位基因 a 未校正的平方和）：
   - $C_J = \sum_j y_j^2 / N_j = T$（每份拷贝自成一组，$y_j^2 / 1 = y_j$，加起来就是 T）；
   - $C_I = \sum_i S_i^2 / N_i = \sum_i S_i^2 / 2$；
   - $C_H = \sum_h S_h^2 / N_h$；
   - $C_P = \sum_p S_p^2 / N_p$；
   - $C_T = T^2 / N$。

   相邻两层的 C 之差就是平方和（每一层：等位基因 a 校正的平方和），**总平方和的四个分量：$SS = SS_J + SS_I + SS_H + SS_P$**：

   $SS_J = C_J - C_I$

   $SS_I = C_I - C_H$

   $SS_H = C_H - C_P$

   $SS_P = C_P - C_T$

2. **均方**：均方 = 平方和 ÷ 自由度，自由度 = 本层组数 − 上一层组数（2I 份拷贝、I 个个体、H 个 habitat、P 个 patch）：

   $MS_J = \frac{SS_J}{2I - I} = \frac{SS_J}{I}$（2I 份拷贝 − I 个个体）

   $MS_I = \frac{SS_I}{I - H}$（I 个个体 − H 个 habitat）

   $MS_H = \frac{SS_H}{H - P}$（H 个 habitat − P 个 patch）

   $MS_P = \frac{SS_P}{P - 1}$（P 个 patch − 1 个整体）

3. **反解分量**：每个均方的期望都混有本层及以下各层的分量（写成矩阵即 $E[\mathbf{MS}] = K\boldsymbol{\sigma}^2$，K 为下三角矩阵）：

   - $E[MS_J] = k_J\sigma_J^2 = \sigma_J^2$
   - $E[MS_I] = k_J\sigma_J^2 + k_I\sigma_I^2 = \sigma_J^2 + 2\sigma_I^2$
   - $E[MS_H] = k_J\sigma_J^2 + k_I\sigma_I^2 + k_{HH}\sigma_H^2$
   - $E[MS_P] = k_J\sigma_J^2 + k_I\sigma_I^2 + k_{PH}\sigma_H^2 + k_{PP}\sigma_P^2$

   $$
   \begin{bmatrix} E[MS_J] \\ E[MS_I] \\ E[MS_H] \\ E[MS_P] \end{bmatrix} = \begin{bmatrix} N_j & 0 & 0 & 0 \\ N_j & N_i & 0 & 0 \\ N_j & N_i & k_{HH} & 0 \\ N_j & N_i & k_{PH} & k_{PP} \end{bmatrix} \begin{bmatrix} \sigma_J^2 \\ \sigma_I^2 \\ \sigma_H^2 \\ \sigma_P^2 \end{bmatrix}
   $$

   k 是组的有效拷贝数，只取决于各组大小（$p(h)$ 为 habitat h 所在的 patch）：

   - $k_J = 1$（每份拷贝自成一组）
   - $k_I = 2$（每个个体 2 份拷贝）
   - $k_{HH} = \frac{N - \sum_h N_h^2 / N_{p(h)}}{H - P}$
   - $k_{PH} = \frac{\sum_h N_h^2 / N_{p(h)} - \sum_h N_h^2 / N}{P - 1}$
   - $k_{PP} = \frac{N - \sum_p N_p^2 / N}{P - 1}$

   各组大小相同时，$k_{HH} = k_{PH}$ = 每个 habitat 的拷贝数，$k_{PP}$ = 每个 patch 的拷贝数。

   **从下往上依次解出**：

   $\sigma_J^2 = MS_J / k_J = MS_J$

   $\sigma_I^2 = (MS_I - MS_J) / k_I = (MS_I - MS_J) / 2$

   $\sigma_H^2 = (MS_H - MS_I) / k_{HH}$

   $\sigma_P^2 = (MS_P - MS_I - k_{PH}\sigma_H^2) / k_{PP}$

   $$
   \begin{bmatrix} \sigma_J^2 \\ \sigma_I^2 \\ \sigma_H^2 \\ \sigma_P^2 \end{bmatrix} = K^{-1} \begin{bmatrix} MS_J \\ MS_I \\ MS_H \\ MS_P \end{bmatrix} = \begin{bmatrix} 1 & 0 & 0 & 0 \\ -\frac{1}{2} & \frac{1}{2} & 0 & 0 \\ 0 & -\frac{1}{k_{HH}} & \frac{1}{k_{HH}} & 0 \\ 0 & \frac{k_{PH} - k_{HH}}{k_{HH} k_{PP}} & -\frac{k_{PH}}{k_{HH} k_{PP}} & \frac{1}{k_{PP}} \end{bmatrix} \begin{bmatrix} MS_J \\ MS_I \\ MS_H \\ MS_P \end{bmatrix}
   $$

   <span style="color:red">*<u>最后对 a 求和，再对位点平均。</u>*</span>

   - **对 a 求和**：上面每个等位基因 a 各得一组分量，描述的只是指示变量 y 的方差；杂合度 $H = \sum_a p_a(1 - p_a)$ 正是所有等位基因的 y 方差之和，所以把四个分量分别对 a 求和，就得到杂合度在四层上的分解（$h_i$ 到 $h_m$）。
   - **对位点平均**：每个位点是同一过程的一次独立重复，平均后得到「每个位点」的分量，和未校正的杂合度（也对位点平均）口径一致。
   - **F 用平均后的分量相除**：先平均再相除，而不是每个位点各算一个 F 再平均；多态性低的位点分量小、权重也小，单态位点（分量全为 0）不会出现 0/0。hierfstat `varcomp.glob` 对位点求和再相除，位点数 L 在分子分母中约掉，F 相同。

Yang 校正：（1）由均方的期望反解，抽样波动被扣除，不会被误算成层间差异；（2）若某一层没有重复（自由度为 0），分量无法估计。

## 9. 等位基因数与固定位点

等位基因数是每个位点上出现过的等位基因种数，只剩一种等位基因的位点为固定位点。等位基因数对稀有等位基因比杂合度更敏感，瓶颈后先下降；固定位点数反映漂变的累积。

- 合并：把所有 habitat 合起来（用 $\bar{p}_a$）数每个位点的等位基因种数，再对位点平均；固定位点数为合并后只剩一种等位基因的位点个数。
- 按 habitat：每个 habitat 各自数一次，再对位点和 habitat 平均；固定位点数在每个 habitat 内各数一次，再对 habitat 平均。
- 按 patch（仅分层模式）：每个 patch 各自数一次，再对 patch 平均。

## 10. 文献

- Nei M. (1973) Analysis of gene diversity in subdivided populations. PNAS 70: 3321–3323.
- Nei M., Chesser R. K. (1983) Estimation of fixation indices and gene diversities. Annals of Human Genetics 47: 253–259.
- Weir B. S., Cockerham C. C. (1984) Estimating F-statistics for the analysis of population structure. Evolution 38: 1358–1370.
- Nei M. (1987) Molecular Evolutionary Genetics. Columbia University Press.
- Yang R.-C. (1998) Estimating hierarchical F-statistics. Evolution 52: 950–956.
- Goudet J. (2005) Hierfstat, a package for R to compute and test variance components and F-statistics. Molecular Ecology Notes 5: 184–186.
