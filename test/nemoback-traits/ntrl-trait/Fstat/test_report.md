# ntrl F-statistics -- test report

Generated on 2026-12-02 by `test_ntrl_fstat.py` and `test_ntrl_fstat_equivalence.py` (+ `hierfstat_reference.R`) in this folder.

**Scope.** The neutral-marker (ntrl) F-statistics of MetaIBM4Nemo: three stateless mixins that collect the ntrl genotypes of one species and compute heterozygosities, F-statistics and allele numbers at three levels.

| level | collector -> returns | statistics (one value per call) |
|---|---|---|
| habitat | `get_hab_ntrl_genotype_array(species_id, pool_name)` -> (n, L, 2) or None | `hab_ntrl_statistics(genotype_array, ntrl_all, statistic)`: 12 names |
| patch | `get_patch_ntrl_genotype_arrays(...)` -> {hab: (n, L, 2)} | `patch_ntrl_statistics(...)`: 32 names (raw, `_nei`, `_wc`, allele counts) |
| metacommunity | `get_meta_ntrl_genotype_arrays(...)` -> {patch: {hab: (n, L, 2)}} | `meta_ntrl_statistics(...)`: 23 hierarchy names (raw, `_yang`, patch allele counts) + every patch name with all habitats as demes |

Code under test is the working tree on top of HEAD `ff44af3`, uncommitted:

- `metaibm/habitat_ntrl.py`, `metaibm/patch_ntrl.py`, `metaibm/metacommunity_ntrl.py` (new files);
- the host lines `class habitat(habitat_ntrl)`, `class patch(patch_ntrl)`, `class metacommunity(metacommunity_ntrl, metacommunity_global_habitat_network)` in `metaibm/habitat.py`, `patch.py`, `metacommunity.py`.

**Side effects: none.** Only the 4 files of this folder were written. `metaibm/` is imported read-only (`-B`, `sys.dont_write_bytecode`): no `__pycache__`. Nemo runs, datasets and hierfstat output live in temporary directories, removed at the end. `git status` and the md5 of every file in `metaibm/` and in `examples/ntrl-examples/ntrl-Fstat/` were the same before and after the runs.

## Environment

- HEAD `ff44af3`, branch `features/developing`.
- Conda env `metaibm-nemo-test6`: Python 3.11.18, numpy 2.4.6, macOS 15.7.3 arm64; pynemo `_nemo.cpython-311-darwin.so` md5 `201e8c8968f2e8b2e323b4827e0a0112`.
- R 4.4.1, hierfstat 0.5.11 + jsonlite, from a separate R library passed with `--rlib`.
- Every group runs in its own child process with fixed seeds (Nemo's RAND is process-global).

| file | md5 |
|---|---|
| `metaibm/habitat_ntrl.py` | `3304d3f048ac6c927edb4de4bbb3c37d` |
| `metaibm/patch_ntrl.py` | `a932efa49226fcce0e2bf9d4b3db42ec` |
| `metaibm/metacommunity_ntrl.py` | `e654660d2bf19a1c4abdfaa4a39151fc` |
| `metaibm/habitat.py` | `d0c68bbb301cf98533ead4381c19d1ef` |
| `metaibm/patch.py` | `a33f88055010de1ed8fe17daf6476cf0` |
| `metaibm/metacommunity.py` | `8515c905603c94beb5df3100280d3c37` |

## Files and how to run

| file | what it tests |
|---|---|
| `test_ntrl_fstat.py` | regular tests, 7 groups: `habitat` `patch` `meta` `names` `invariance` `mc` `lifecycle` |
| `test_ntrl_fstat_equivalence.py` | equivalence with Nemo's own `fstat` / `fstWC` (`nemo`) and with R hierfstat (`hierfstat`), on the same genotypes |
| `hierfstat_reference.R` | the hierfstat side, called by the equivalence test |

```
cd test/nemoback-traits/ntrl-trait/Fstat
PYTHONDONTWRITEBYTECODE=1 ~/miniconda3/envs/metaibm-nemo-test6/bin/python -B test_ntrl_fstat.py                                  # ~21 s, exit 1 on any FAIL
PYTHONDONTWRITEBYTECODE=1 ~/miniconda3/envs/metaibm-nemo-test6/bin/python -B test_ntrl_fstat_equivalence.py --rlib <R library>   # ~160 s (R ~140 s)
```

- One group: append its name, e.g. `test_ntrl_fstat.py mc` or `test_ntrl_fstat_equivalence.py nemo`.
- `--rlib`: an R library holding hierfstat, when it is not in R's default libraries; without hierfstat the `hierfstat` group is reported as SKIP.
- `--keep <dir>`: keep datasets, Nemo and hierfstat output in `<dir>` (a rerun reuses the hierfstat output already there).
- `hierfstat` uses the Nemo datasets only when both groups run in one call.

## Oracles

All oracles live in the test code only.

- **hand-calculated values** (exact fractions in the code, with the derivation in comments):
  - habitat A (n 4, K 3, L 2): every habitat statistic;
  - patch {A, B} (n 4 + 2): raw, Nei & Chesser, allele counts (harmonic n = 8/3, e.g. `fst_nei` = 9/41);
  - WC84 {C, D} (K 2, n 2 + 2): a = 1/2, b = 0, c = 1/4, so `fst_wc` = 2/3, `fis_wc` = 0;
  - metacommunity {patch1: {A, B}, patch2: {E}}: raw hierarchy, e.g. `hm` = 643/1024, `f_pm` = 277/643.
- **loop references**, written from the papers, individual by individual and allele by allele:
  - habitat: counts of allele copies and heterozygotes;
  - Nei & Chesser (1983) as in hierfstat `basic.stats` (habitats equal, harmonic n);
  - WC84 eq. 2-4 in the paper's form p̄(1 − p̄) − (r − 1)/r s²;
  - allele numbers from Python sets.
- **Yang (1998) from quadratic forms**, independent of the source's C / SS bookkeeping:
  - SS_Y = |A_Y y|², with A_Y the difference of the group-mean projections of two adjacent levels;
  - K_YX = Σ_{groups g of level X} |A_Y 1_g|² / df_Y;
  - σ solved per allele, summed over alleles, averaged over loci.
- **identities and invariances**: 1 − F_IT = (1 − F_IS)(1 − F_ST); the hierarchy products; ht − hs = Σ_u Var_h(p_u); order of individuals / habitats / patches, strand swap, allele relabelling, unused allele states, locus subsets, duplicated individuals.
- **Monte Carlo** with known parameters:
  - Balding-Nichols habitat frequencies with θ, nested for patches (θ_P, θ_H);
  - the second allele copy identical by descent with P = f;
  - each statistic minus its exact expectation, mean over replicates, |z| < 4.
- **direct TTrait reads**: the microsite grid and the pools walked by hand, alleles read with `TTrait.get_allele(locus, strand)`.
- **Nemo**: pynemo `NemoSim` with `stat adlt.fstat adlt.fstWC`; at the recorded generations the adults' genotypes of every non-empty Nemo patch become one habitat each.
- **hierfstat 0.5.11**: `getal`, `basic.stats` (`pop.freq`, `Ho`, `Hs`, `perloc`, `overall`), `nb.alleles`, `wc`, `varcomp.glob`.
  - hierfstat quirks handled in `hierfstat_reference.R`:
    - one locus: run on the locus and a copy of it;
    - `pop.freq` tables carry no allele names: rows = the alleles present, ascending, named from `getal`;
    - `nb.alleles` needs ≥ 2 pops: the pooled count is the row count of `pop.freq`;
    - `wc` stops on a locus with one allele: it runs on the polymorphic loci (a monomorphic locus has a = b = c = 0).
  - Every dataset gets 4 habitat → patch groupings for the hierarchy: pairs, random contiguous blocks, one patch, one patch per habitat.

**Degenerate data.** Some statistics are 0 / 0 when there is only one habitat, every habitat has n = 1, every locus is monomorphic, or every habitat is fixed. In the equivalence test a difference on such data is a NOTE, by data class. A difference on any other data is a FAIL.

## Results

`test_ntrl_fstat.py`: PASS 94, FAIL 0, NOTE 5 (21 s). `test_ntrl_fstat_equivalence.py`: PASS 20, FAIL 0, NOTE 9 (161 s).

### `habitat` -- `hab_ntrl_statistics`

| status | check | measured |
|---|---|---|
| PASS | H1 hand-calculated habitat A: every statistic | 12 values, max \|diff\| 5.6e-17 |
| PASS | H2 60 random habitats (n 1-60, K 2-30, L 1-12, f −0.5..0.8) vs loop reference | 720 values, max \|diff\| 2.2e-16 |
| PASS | H3 `genotype_array` None: every statistic nan, an unknown name too | |
| PASS | H4 unknown statistic → `ValueError` naming it | `Unsupported ntrl statistic: Ho` |
| PASS | H5 n = 1: `hs_nei`, `fis_nei` nan; raw values finite | |
| PASS | H6 every locus fixed: ho = hs = hs_nei = 0, fis / fis_nei nan, allnb 1, fixloc = L | |
| PASS | H7 allele ≥ `ntrl_all` → `ValueError` (no spill into the next locus) | |

### `patch` -- `patch_ntrl_statistics`

| status | check | measured |
|---|---|---|
| PASS | P1 hand-calculated patch {A, B}: raw, Nei & Chesser, allele counts | 23 values, max \|diff\| 1.1e-16 |
| PASS | P2 hand-calculated WC84 {C, D} | 9 values, max \|diff\| 1.1e-16 |
| PASS | P3 80 random patches (2-6 habitats, n 1-40) vs loop references: all 32 statistics | 2560 values, max \|diff\| 1.1e-15 |
| PASS | P4 1 − fit = (1 − fis)(1 − fst) for raw, `_nei`, `_wc` | 240, max 6.7e-16 |
| PASS | P5 ht_array − hs_array = Σ over alleles of the variance of habitat frequencies | 80, max 2.8e-16 |
| PASS | P6 / P7 empty dict: every statistic nan; unknown statistic → `ValueError` | |
| PASS | P8 / P9 one habitat: patch value == habitat value; ht = hs, fst = 0, fixloch = fixloc; every `_wc` nan | |
| PASS | P10 every habitat n = 1: every `_nei` and `_wc` nan, raw values finite | |
| PASS | P11 monomorphic, 300 random unequal size vectors: every F (raw, `_nei`, `_wc`) nan; ho = hs = ht = 0 | |
| PASS | P12 every habitat fixed for its own allele, same 300 size vectors: fst = fit = 1 (all three), fis nan (all three) | |
| PASS | P13-P15 WC helpers: equal sizes → n_c = n̄; WC == the paper form; `ho_wc` = Ho of all individuals pooled | |

### `meta` -- `meta_ntrl_statistics`

| status | check | measured |
|---|---|---|
| PASS | M1 hand-calculated raw hierarchy | 13 values, max \|diff\| 1.1e-16 |
| PASS | M2 50 random metacommunities (2-4 patches × 1-4 habitats, n 1-20): 23 hierarchy statistics vs references (raw loops, Yang from quadratic forms, sets) | 1127 values, max \|diff\| 2.1e-14 |
| PASS | M3 every patch one habitat (H = P): Yang nan, raw as the reference | 23 values |
| PASS | M4 every non-hierarchy name == `patch_ntrl_statistics` of all habitats as demes | 1600 values, identical |
| PASS | M5 (1−f_ih)(1−f_hp) = 1−f_ip, (1−f_hp)(1−f_pm) = 1−f_hm, (1−f_ih)(1−f_hp)(1−f_pm) = 1−f_im, raw and `_yang` | 99, max 2.2e-16 |
| PASS | M6 `hi_yang` == `ho_wc` == Ho of all individuals pooled | 49, max 2.2e-16 |
| PASS | M8 one patch: every `_yang` nan; raw f_pm = 0, f_hp = f_hm | |
| PASS | M9 / M10 empty dict: every statistic nan; unknown statistic → `ValueError` from the patch route | |

### `names` -- names, docstrings, comments, manual

| status | check | measured |
|---|---|---|
| PASS | N1 dispatch names == the names covered here, no duplicates | habitat 12, patch 32, meta hierarchy 23 |
| PASS | N2 docstring names == dispatch names (meta Non-Hierarchy == patch) | |
| PASS | N3 every `shape=(...)` in the dispatch comments == the returned shape | 67 comments |
| PASS | N4 every statistic name in section 1 of `USER-MANNUAL-ntrl-F-statistics.md` is accepted by its method | 71 names |

### `invariance`

25 random metacommunities; every scalar statistic of the hierarchy and of the non-hierarchy, all PASS:

| check | max \|diff\| |
|---|---|
| I1 individuals shuffled within habitats | 0 |
| I2 habitats and patches in reverse order (scalars; `hab_allele_num_array`, `patch_allele_num_array` rows reversed) | 4.4e-16 |
| I3 strands swapped | 0 |
| I4 allele labels permuted (scalars; `freq_array` columns permuted) | 3.3e-16 |
| I5 `ntrl_all` + 3 unused allele states (scalars; `freq_array` gets 3 zero columns) | 2.2e-16 |
| I6 locus subset and order: every each-locus array follows the loci | 0 |
| I7 every individual duplicated: raw statistics and allele counts unchanged | 0 |

### `mc` -- Monte Carlo

Patch: L 40, K 4, 150 replicates per setting; bias = mean(statistic − exact expectation):

| status | expectation | θ 0.1, f 0.2, 8 × n 15 | θ 0, f 0, 5 × n 4 | θ 0.3, f 0.6, 12 × n 6 |
|---|---|---|---|---|
| PASS | MC1 E[ho] = E[ho_wc] = (1 − f)(1 − θ) He0 | z −0.89 | +1.35 | +0.70 |
| PASS | MC2 raw E[hs] = (1 − θ) He0 (1 − (1 + f)/2n) | −0.55 | +0.76 | +0.13 |
| PASS | MC2 raw E[ht] = He0 (1 − θ/H) − (1 − θ) He0 (1 + f)/(2nH) | −0.81 | +0.35 | +0.47 |
| PASS | MC3 E[hs_nei] = (1 − θ) He0 | −0.52 | +0.49 | +0.08 |
| PASS | MC3 E[ht_nei] = He0 (1 − θ/H) | −0.80 | +0.30 | +0.46 |
| PASS | MC4 E[hs_wc] = E[b + c] = (1 − θ) He0 | −0.52 | +0.49 | +0.08 |
| PASS | MC4 E[ht_wc] = E[a + b + c] = He0 | −0.81 | +0.22 | +0.47 |

F ratios, unequal sizes 3-40 (8 habitats), θ 0.1, f 0.2, L 100, 100 replicates:

| status | check | mean − target, z |
|---|---|---|
| PASS | MC5 `fst_wc` estimates θ | −0.00058, −1.38 |
| PASS | MC5 `fis_wc` estimates f | −0.00019, −0.32 |
| PASS | MC5 `fit_wc` estimates 1 − (1 − θ)(1 − f) | −0.00064, −0.99 |
| NOTE | MC6 same data: mean `fst` 0.1442 (raw, inflated by sampling), `fst_nei` 0.0882 (≈ θ(H − 1)/(H − θ) = 0.0886 for the sampled habitats), `fst_wc` 0.0994 | |

Yang, 8 patches × 1-4 habitats × n 2-30 (unequal), θ_P 0.15, θ_H 0.1, f 0.2, L 80, 100 replicates:

| status | check | z |
|---|---|---|
| PASS | MC7 E[hm_yang] = He0; E[hp_yang] = (1 − θ_P) He0; E[hh_yang] = (1 − θ_P)(1 − θ_H) He0; E[hi_yang] = (1 − θ_P)(1 − θ_H)(1 − f) He0 | +0.73, +0.53, +0.45, −1.22 |
| PASS | MC8 `f_pm_yang` → 0.15, `f_hp_yang` → 0.10, `f_ih_yang` → 0.20, `f_hm_yang` → 0.235, `f_im_yang` → 0.388 | −0.04, +0.12, +2.89, +0.03, +1.75 |
| NOTE | MC9 same data: raw `f_pm` 0.1945, `f_hp` 0.1076 (inflated by sampling) | |
| NOTE | MC10 sizes 3 / 3 / 60, θ 0.1, f 0.3: `hs_nei` − (1 − θ) He0 = +0.0005 ± 0.0010 | |

### `lifecycle` -- real MetaIBM objects

Life cycle: 3 patches with 3 / 2 / 1 habitats (5×5 down to 1×1), dormancy pool 6; sp1 (K 6, L 8) everywhere, sp2 (K 2, L 5) only in patch1. Each of 10 steps runs dead selection, sexual reproduction, dispersal within patches, then collects; after that germination from the offspring, immigrant and dormancy pools, dormancy and clearing.

| status | check | measured |
|---|---|---|
| PASS | W1 MRO: habitat → habitat_ntrl; patch → patch_ntrl; metacommunity → metacommunity_ntrl → metacommunity_global_habitat_network | |
| PASS | W2 no mixin method name defined anywhere else in its host's MRO | no clash |
| PASS | W3 mixins stateless: no `__init__`, only methods / static methods | |
| PASS | C1 habitat collector == direct `TTrait.get_allele(locus, strand)` reads of the same individuals | 600 (step × pool set × species × habitat) |
| PASS | C2 None when the species is absent; else int (n, ntrl_loci, 2), alleles in [0, ntrl_all) | 600 |
| PASS | C3 / C4 patch and metacommunity dicts: key present iff non-empty, value == the level below | 600 / 300 |
| PASS | C5 host-bound calls == mixin class calls, 3 levels | 704 |
| PASS | C6 ranges on real data: 0 ≤ ho ≤ 1, hs ≤ ht, hh ≤ hp ≤ hm, allele numbers and fixed loci ordered by level | 88 |
| PASS | C7 several pools == the single pools concatenated in `pool_name` order | 120 |
| PASS | C8 collecting changes nothing (ids at microsites and in pools, minted / recycled) | 10 steps |
| PASS | C0 no exception while collecting and computing | 10 steps |
| PASS | C9 absent species: {} / {} / None, statistics nan | |
| NOTE | C10 individuals read over 10 steps | microsite 834, offspring 277, immigrant 54, dormancy 251, all four pools 1416 |
| PASS | C11 after clearing everything: minted == recycled | sp1 405 / 405, sp2 20 / 20 |

### `nemo` -- Nemo's own `fstat` / `fstWC`

61 configs: 31 hand-picked boundary configs and 30 random ones. They vary:

- mating system: random, polygyny, monogamy, selfing, cloning, hermaphrodite;
- patch capacity 1-150 (equal and unequal), 1-60 patches;
- K 2-256, L 1-70;
- mutation models 0 / 1 / 2, init models 0 / 1 / 2;
- island, stepping-stone and propagule-pool dispersal;
- up to 400 generations, until fixation.

They gave 144 datasets: regular 101, monomorphic 25, one habitat 11, every habitat fixed 4, every habitat n = 1 3. `tiny_patches_cap1` had no adults at the recorded generations.

| status | check | measured |
|---|---|---|
| PASS | E1 `allnb`, `allnbh`, `fixloc`, `fixloch` == Nemo `allnb`, `allnbp`, `fixloc`, `fixlocp`, any sizes | 404, max \|diff\| 3.6e-15 |
| PASS | E2 `fis_wc`, `fst_wc`, `fit_wc` == Nemo `fis.WC`, `fst.WC`, `fit.WC`, any sizes | 303, max 4.5e-14 |
| PASS | E3 `ho_wc` == Nemo `ho` (pooled over individuals), any sizes | 101, max 2.2e-16 |
| PASS | E4 `ho`, `hs_nei`, `ht_nei`, `fis_nei`, `fst_nei`, `fit_nei` == Nemo `ho`, `hsnei`, `htnei`, `fis`, `fst`, `fit`, equal habitat sizes | 264, max 7.5e-15 |
| PASS | E5 raw `hs` == Nemo's raw hs taken back out of `hsnei`, any sizes | 101, max 5.0e-16 |
| NOTE | E2 degenerate: every habitat fixed | 11 equal; 1 differs: `long_drift_fixation` g400 `fis_wc` ours nan, Nemo 1 |
| NOTE | E7 unequal habitat sizes, regular data (57 datasets): ours vs Nemo `ho` / Nei columns | median \|diff\| `ho` 0.009, `hs_nei` 0.0003, `ht_nei` 0.0043, `fis_nei` 0.018, `fst_nei` 0.007, `fit_nei` 0.01 (max 0.32 / 0.10 / 0.13 / 0.82 / 1.24 / 0.30) |

### `hierfstat` -- R hierfstat 0.5.11

221 datasets: the 144 Nemo datasets, 17 synthetic edge cases and 60 structured random datasets (2-15 habitats, n 1-60, K 2-40, L 1-15, θ 0-0.8, f −0.6-1). They gave 814 habitat → patch groupings.

| status | check | measured |
|---|---|---|
| PASS | F1 habitat `freq_array` == `pop.freq` | 1449 habitats, max \|diff\| 5.0e-16 |
| PASS | F2 habitat `ho_array`, `hs_nei_array`; `ho`, `hs_nei`, `fis_nei` == `basic.stats` Ho, Hs of that pop | 1067, max 4.6e-14 |
| PASS | F3 habitat raw `hs_array`, `hs`, `fis` == from `pop.freq` and Ho | 1067, max 3.1e-14 |
| PASS | F4 patch `freq_array` == mean over pops of `pop.freq` | 221, max 5.0e-16 |
| PASS | F5 `ho_array`, `hs_nei_array`, `ht_nei_array` == `basic.stats` perloc Ho, Hs, Ht | 171, max 1.3e-15 |
| PASS | F6 `ho`, `hs_nei`, `ht_nei`, `fis_nei`, `fst_nei` == `basic.stats` overall; `fit_nei` == 1 − Ho/Ht | 171, max 3.8e-14 |
| PASS | F7 raw `hs_array`, `ht_array`, `hs`, `ht`, `fis`, `fst`, `fit` == from `pop.freq` and Ho | 171, max 1.8e-13 |
| PASS | F8 every allele count of the habitat and patch levels == `nb.alleles` / `pop.freq` rows | 221, identical |
| PASS | F9 `fst_wc`, `fis_wc` == `wc` FST, FIS; `fit_wc` == (Σa + Σb) / Σ(a + b + c) | 171, max 1.2e-15 |
| PASS | F10 `ho_wc_array`, `hs_wc_array`, `ht_wc_array` == `wc` sigma.loc (polymorphic loci), 0 at loci with one allele | 171, max 1.2e-15 |
| PASS | F11 `hi_yang` ... `hm_yang` == `varcomp.glob` overall / L | 308 groupings, max 3.9e-15 |
| PASS | F12 the six `f_*_yang` == `varcomp.glob` F | 308, max 1.5e-14 |
| PASS | F13 raw hierarchy `hi` `hh` `hp` `hm` and its six F == from `basic.stats` Ho and `pop.freq` | 650, max 3.7e-14 |
| PASS | F14 `patch_allele_num_array`, `allnbp`, `fixlocp` == `nb.alleles` with pop = patch | 814, identical |
| NOTE | F11 degenerate: one patch or one habitat per patch (442), every habitat n = 1 (12) | ours nan, hierfstat 0 (its F is NaN there, equal to ours) |
| NOTE | F9 / F10 degenerate: every habitat n = 1 (6 / 7 datasets) | ours nan, hierfstat 0 or per-locus values |
| NOTE | F16 no hierfstat value | `wc`: no polymorphic locus × 29, one pop × 9 |

## Known differences (recorded, not judged)

- **Unequal habitat sizes, Nemo's Nei columns** (E7). Nemo pools `ho` and `ht` over individuals but weights `hs` per patch. Ours (and hierfstat `basic.stats`) count every habitat equally. At equal sizes the two agree (E4), and the raw `hs` agrees at any sizes (E5). Nemo's pooled `ho` equals our `ho_wc` (E3).
- **Every habitat fixed for a different allele**: `fis_wc` is nan here (b = c = 0, 0 / 0), and Nemo gives 1. P12 checks nan on 300 size vectors.
- **hierfstat on data without replication** (all n = 1; one patch; one habitat per patch): hierfstat sums NaN components with `na.rm` and reports 0 for the variance components and WC sigmas. Ours stays nan. The F values agree (both NaN).
- **hierfstat `wc` stops** on a dataset where every locus has one allele, and on one pop. Our `_wc` F values there are nan (P9, P11).

## Sensitivity check (one-off)

To confirm that the suites detect errors, 18 bugs were injected one at a time into a copy of `metaibm/`. Both suites were then run against the copy; the working tree was not touched. Checks that failed:

| injected bug | `test_ntrl_fstat.py` | `test_ntrl_fstat_equivalence.py` |
|---|---|---|
| habitat `hs_nei` with n/n instead of n/(n − 1) | H1 H2 H5 P8 | F2 |
| habitat `fixloc` counts loci with ≤ 2 alleles | H2 | F8 |
| collector: strands swapped | C1 | -- (collectors are not in this suite) |
| collector: every pool read as `offspring_pool` | C1 C2 C3 | -- |
| patch: arithmetic instead of harmonic mean n | P1 P3 | F5 F6 |
| patch `ht_nei` without the Ho term | P1 P3 MC3 | E4 F5 F6 |
| WC: c = h̄ instead of h̄ / 2 | P2 P3 P14 P15 M6 MC1 MC4 MC5 | E2 E3 F9 F10 |
| WC: n_c = n̄ | P3 MC5 | E2 F9 F10 |
| WC: pq̄ back in the paper form p̄(1 − p̄) − (r − 1)/r s² (round-off) | P12 | -- |
| WC: p̄ divided by H · n̄ instead of Σ n_h (round-off) | P11 | -- |
| patch `fixloch` not divided by H | P1 P3 P11 | E1 F8 |
| patch `ho` weighted by habitat sizes | P1 P3 M1 M2 | F5 F6 F7 F13 |
| meta `hm` from habitat-mean instead of patch-mean frequencies | M1 M2 | F13 |
| Yang K⁻¹: sign of the k_PH entry | M2 MC7 MC8 | F11 F12 |
| Yang k_HH divided by the patch degrees of freedom | M2 MC7 MC8 | F11 F12 |
| `f_hp_yang` with σ_P instead of σ_H | M2 M5 MC8 | F12 |
| `patch_allele_num_array` = largest habitat count | M2 | F14 |
| meta collector keeps empty patches | C4 C0 C9 | -- |

All 18 are caught by `test_ntrl_fstat.py`, and the 14 statistic bugs also by the equivalence test. The two round-off bugs change values only on degenerate data, which the equivalence test does not judge (NOTE). Without any injected bug both suites pass.
