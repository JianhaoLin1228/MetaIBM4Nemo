# MetaIBM4Nemo v0.0.0

**MetaIBM4Nemo** combines two eco-evolutionary simulators into a single workflow: **MetaIBM** (Python) runs the spatial landscape and ecological life cycle of a metacommunity, while **Nemo** (C++, through its Python bindings `pynemo`) manages every individual's genome and genetics.

In practice, MetaIBM controls where individuals live and what happens to them ecologically (selection, dispersal, colonization, germination, dormancy, disturbance), while Nemo stores each individual's multi-locus genome, computes its trait values, and generates offspring with recombination and mutation.

| Role | MetaIBM (Python) | Nemo (C++, via `pynemo`) |
|---|---|---|
| **Landscape** | Metacommunity → patch → habitat → microsite hierarchy, plus environmental variables | — |
| **Individuals** | Spatial location, species identity, and sex | Multi-locus genome and computed trait values |
| **Life cycle** | Selection, reproduction, dispersal, colonization, germination, dormancy, disturbance | Creating founders, clones, and sexual offspring (recombination + mutation); reclaiming C++ memory when individuals die |
| **Output** | Species and phenotype time-series tables, figures, neutral-marker F-statistics | — |

---

## Installation

MetaIBM4Nemo‘s `setup.py` or `pyproject.toml` will be released soon.

### Requirements

| Component | Requirement |
|---|---|
| Python | ≥ 3.10 |
| Python packages | `numpy` ≥ 1.24, `pandas` ≥ 2.0, `matplotlib` ≥ 3.7, `seaborn` ≥ 0.12 |
| `pynemo` | Built from Glab in Bitbucket `ecoevo/metaibm-nemo`, branch `development/pynemo_release` |
| Build tools (for `pynemo`) | A C++17 compiler, [GSL](https://www.gnu.org/software/gsl/) ≥ 2.0 (with headers), and [SWIG](https://www.swig.org) ≥ 4.0.2 |

### 1. Create a Python environment

```bash
conda create -n metaibm4nemo python=3.11 numpy pandas matplotlib seaborn
conda activate metaibm4nemo
```

### 2. Build and install `pynemo`

First, install GSL and SWIG:

- **macOS (Homebrew):**
  
  ```bash
  brew install gsl swig
  export CPATH=$(brew --prefix)/include LIBRARY_PATH=$(brew --prefix)/lib
  ```
  Run the `export` line in the same shell before running `pip install .` below so the compiler can find Homebrew's headers and libraries.
- **Linux (Debian / Ubuntu):**
  ```bash
  sudo apt install build-essential libgsl-dev swig
  ```

Next, with your `metaibm4nemo` environment active, clone the `development/pynemo_release` branch and compile it:

```bash
git clone -b development/pynemo_release https://bitbucket.org/ecoevo/metaibm-nemo.git
cd metaibm-nemo
pip install .
```

Running `pip install .` invokes SWIG and compiles Nemo automatically. MetaIBM4Nemo relies on five methods added on this branch — run this check to make sure they are present:

```bash
python -c "from pynemo import nemo; print(all(hasattr(c, m) for c, m in [(nemo.Individual, 'make_copy'), (nemo.IndFactory, 'makeClonedOffsprg'), (nemo.TTrait, 'set_allele_bit'), (nemo.TTrait, 'get_value'), (nemo.TTrait, 'get_wolb_value')]))"
```

This should print `True`. If it prints `False`, a different branch or version of `pynemo` is installed in your environment.

### 3. Clone MetaIBM4Nemo

```bash
git clone https://github.com/JianhaoLin1228/MetaIBM4Nemo.git
cd MetaIBM4Nemo
```

Any script placed in the repository root can `import metaibm` directly. Scripts and notebooks inside `examples/` and `test/` import a local `bootstrap_metaibm.py` helper first, which adds the repository root to `sys.path` automatically.

---

## How MetaIBM4Nemo works

- **One `indfactory` per species.** Calling `indfactory(species_id, pheno_name_ls, nemo_params, trait_keys, seed, metaibm_nemo_params)` initializes a lightweight Nemo instance from that species' `pynemo.params.SimParameters` and uses it as an individual factory. Nemo never steps this simulation forward in time — MetaIBM runs the simulation loop and simply asks the factory to produce individuals whenever needed.
- **Seven supported trait types.** Pass `trait_keys` to choose which Nemo traits a species carries:
  - `quant` — quantitative traits (phenotypes compared against local environmental values during selection);
  - `fdisp` / `mdisp` — female and male dispersal traits, which can directly control individual dispersal probabilities in MetaIBM (`use_disp_trait=True`);
  - `ntrl` — neutral genetic markers, used to compute population-genetic F-statistics;
  - `delet` (deleterious mutations), `dmi` (Dobzhansky–Muller incompatibilities), and `wolb` (Wolbachia) — inherited across generations and readable from any individual, though not currently used by MetaIBM's ecological processes.
- **Creating individuals.** Each factory provides three ways to create individuals: `make_founder()` (initial founders), `make_clone()` (asexual reproduction: copy + mutation), and `make_offspring()` (sexual reproduction: recombination + mutation). Normally, the life-cycle methods on `habitat`, `patch`, and `metacommunity` call these for you automatically; you only need to call `make_founder()` directly if you want to construct and place custom founders yourself.
- **Memory cleanup (recycling).** Every individual is backed by a C++ object owned by Nemo. During a simulation, MetaIBM's life-cycle methods automatically return dead individuals — and offspring that fail to find an open microsite — to their species' factory so their memory can be reused. At the end of a run, clear all remaining individuals from the landscape and call `purge_recycling_pool()` on each factory (see Step 5 of the Quick start).
- **Nemo parameters that do nothing (or break startup).** Because Nemo's own life cycle (its built-in breeding, dispersal, selection, statistics, and file-output events) never runs, any Nemo parameter used only by those events has no effect. Worse, enabling Nemo's own trait output files can cause initialization to fail. Check the parameter manuals in `examples/` before configuring a species — every parameter is clearly labeled `ON`, `OFF`, or `FORBIDDEN`.
- **Nemo parameters re-implemented by MetaIBM.** Three useful Nemo parameters that would not otherwise take effect are handled on the MetaIBM side instead and passed through `metaibm_nemo_params`: `quanti_init_freq` (founder allele frequencies in di-allelic quantitative trait models), `dispersal_fixed_trait`, and `dispersal_fixed_rate` (fixing the dispersal rate for one sex).
- **Give every habitat its own `global_index`.** A habitat's `global_index` (an integer from `0` to `65535`) tells Nemo which home patch individuals born there belong to. Always assign each habitat a unique index (the default is `0`).
- **Reproducible runs.** To reproduce a run exactly, seed three random number generators: Python's `random`, NumPy's `np.random`, and each `indfactory(seed=...)`. MetaIBM draws from the first two; Nemo draws from the third.

---

## What you can model

- **Multi-scale spatial landscapes:** Build landscapes hierarchically from individuals and microsite grids (`habitat`), to collections of habitats (`patch`), to a full `metacommunity`, with optional mainlands serving as propagule pools.
- **Environmental gradients:** Assign one or more environmental axes per habitat to study abiotic gradients and local adaptation.
- **Multi-locus genetics (via Nemo):** Supports quantitative allele models (`diallelic`, `diallelic_asymmetrical`, `continuous`, and `continuous_in_place`), pleiotropy, dominance, epistasis, genetic maps, and mutation, alongside neutral markers, deleterious mutations, DMIs, dispersal traits, and Wolbachia.
- **Selection:** Choose between `niche_gaussian` (survival drops as phenotype diverges from the local environment) and `neutral_uniform` (trait-independent neutral survival).
- **Reproduction:** Asexual, sexual, or mixed reproductive modes.
- **Mainland colonization:** Propagule rain from mainlands (migrating female–male pairs for sexual species).
- **Flexible dispersal:** Within-patch and between-patch dispersal using uniform, Gaussian, exponential, Cauchy, or power-law kernels, as well as landscape-wide dispersal through the global habitat network.
- **Trait-driven dispersal:** Let each individual's `fdisp` / `mdisp` trait determine whether it emigrates (`use_disp_trait`, `sex_specific`, `disp_cost`).
- **Dormancy and disturbance:** Model seed/egg banks and stochastic ecological disturbances.
- **Trait inspection:** Read trait values and raw alleles for all seven trait types using `individual.get_trait_value(trait_key)` and `individual.get_trait_alleles(trait_key, method)`.
- **Neutral-marker F-statistics:** Compute population-genetic summaries at the habitat, patch, and metacommunity levels, including heterozygosities, F_IS / F_ST / F_IT, Nei & Chesser (1983), Weir & Cockerham (1984), hierarchical Yang (1998) variance components, allele counts, and fixed loci.
- **Outputs:** Export species and phenotype time-series tables (`*.csv.gz`) and diagnostic figures.

---

## Quick start

Here is a minimal, self-contained model with one sexual species evolving on a single 10 × 10 habitat over 20 time steps. Save it as `my_model.py` in the repository root and run `python my_model.py`:

```python
import os
import random
import numpy as np
from pynemo import _nemo
from pynemo.params import SimParameters

import metaibm
from metaibm.indfactory import indfactory

_nemo.cvar.SILENT_RUN = True                  # suppress Nemo's startup banner
os.makedirs('nemo_cache', exist_ok=True)      # Nemo writes its startup log here
random.seed(1)
np.random.seed(1)

# 1. Define a species: one indfactory per species, configured with Nemo parameters
params = SimParameters()
rows = [
    # required to initialize Nemo, though MetaIBM drives the actual simulation
    ('replicates', 1), ('generations', 1), ('patch_number', 1), ('patch_capacity', 1), ('aging', 1),
    ('run_mode', 'silent'), ('root_dir', 'nemo_cache'), ('logfile', 'nemo_cache/nemo.log'), ('filename', 'sp1'),
    # one quantitative trait controlled by 20 loci
    ('quanti_traits', 1), ('quanti_loci', 20), ('quanti_allele_model', 'continuous'),
    ('quanti_init_value', '{{0.5}}'), ('quanti_init_variance', '{{0.001}}'),
    ('quanti_environmental_variance', '{{0.0001}}'),
    ('quanti_mutation_rate', 0.0001), ('quanti_mutation_variance', 0.0025),
]
for key, value in rows:
    params.add(key, value)
sp1_factory = indfactory('sp1', pheno_name_ls=('phenotype-1',), nemo_params=params, trait_keys=('quant',), seed=1)

# 2. Build the landscape: one patch containing a 10 x 10 habitat
meta = metaibm.metacommunity(metacommunity_name='demo')
patch_obj = metaibm.patch(patch_name='patch0', patch_index=0, location=(0, 0))
patch_obj.add_habitat(hab_name='h0', hab_index=0, hab_location=(0, 0), num_env_types=1, env_types_name=('env1',),
                      mean_env_ls=[0.5], var_env_ls=[0.025**2], length=10, width=10, global_index=0)
meta.add_patch(patch_name='patch0', patch_object=patch_obj)

# 3. Create founders in Nemo and place them onto the landscape
meta.meta_initialize({'sp1': sp1_factory}, species_2_phenotype_ls=[[0.5]], reproduce_mode='sexual')

# 4. Run 20 time steps: selection -> sexual reproduction & mutation -> germination -> cleanup
for time_step in range(20):
    meta.meta_dead_selection(base_dead_rate=0.1, fitness_wid=0.5, method='niche_gaussian')
    meta.meta_sex_reproduce_mutate_into_offspring_pool(sexual_birth_rate=1)
    meta.meta_local_germinate_from_offspring_and_immigrant_pool(is_remove=True)
    meta.meta_clear_up_offspring_and_immigrant_pool()
print('individuals:', meta.get_meta_individual_num())

# 5. Clean up: return all individuals to Nemo and release C++ memory
meta.meta_clear_up_microsite_individuals()
sp1_factory.purge_recycling_pool()
print('made %d, recycled %d' % (sp1_factory.minted_num, sp1_factory.recycled_num))
```

Expected output:

```text
individuals: 100
made 850, recycled 850
```

For a complete example — with a mainland, multiple islands, colonization, dispersal, saved outputs, and figures — see `examples/quanti-examples/example2/`.

---

## Project layout

```text
MetaIBM4Nemo/
├── metaibm/
│   ├── __init__.py
│   ├── individual.py
│   ├── indfactory.py
│   ├── habitat.py
│   ├── habitat_ntrl.py
│   ├── patch.py
│   ├── patch_ntrl.py
│   ├── metacommunity.py
│   ├── metacommunity_ntrl.py
│   ├── metacommunity_global_habitat_network.py
│   └── simulator.py
├── examples/
│   ├── quanti-examples/
│   │   ├── USER-MANUAL-quanti-parameters.md
│   │   ├── example1/
│   │   └── example2/
│   ├── disp-examples/
│   │   ├── USER-MANUAL-disp-parameters.md
│   │   └── example1/
│   ├── ALL-Traits-examples/
│   │   ├── user-mannual-read-trait.md
│   │   └── example1/
│   └── ntrl-examples/
│       └── ntrl-Fstat/
│           ├── USER-MANNUAL-ntrl-F-statistics.md
│           ├── MATH-TUTORIAL-ntrl-F-statistics.md
│           └── example1/ … example5/
├── test/
├── experiments/
├── playgrounds/
├── docs-users/
├── docs-developer/
├── requirements.txt
├── CITATION.cff
├── LICENSE.md
└── README.md
```

### `metaibm/`

- `individual.py` — Represents a single individual linked to its underlying Nemo object; provides `get_trait_value()`, `get_trait_alleles()`, and `make_copy()`.
- `indfactory.py` — Manages a species' Nemo backend (`make_founder()`, `make_clone()`, `make_offspring()`, `recycle()`, `purge_recycling_pool()`). This is the only module in MetaIBM4Nemo that imports `pynemo`.
- `habitat.py` — A 2D grid of microsites with local environmental values; handles survival, reproduction, germination, dormancy, disturbance, and dispersal sampling.
- `patch.py` — Groups one or more habitats together; handles patch-level summaries and within-patch dispersal.
- `metacommunity.py` — Top-level container of patches; manages initialization, mainland colonization, between-patch dispersal, disturbance, and exporting tables and figures.
- `metacommunity_global_habitat_network.py` — Mixin for `metacommunity` enabling dispersal across all habitats in the landscape as a single global network.
- `habitat_ntrl.py`, `patch_ntrl.py`, `metacommunity_ntrl.py` — Mixins for `habitat`, `patch`, and `metacommunity` that collect neutral-marker genotypes and calculate F-statistics for one species at a time.
- `simulator.py` — Runs a schedule of `{'target', 'method', 'params', 'start', 'end'}` steps on metacommunity objects and builds landscapes from CSV files.

```python
from metaibm import individual, habitat, patch, metacommunity, simulator
from metaibm.indfactory import indfactory
```

### `examples/`

Hands-on tutorials and parameter manuals (all bilingual, in English and Chinese):

| Folder | What it covers |
|---|---|
| `quanti-examples/` | `USER-MANUAL-quanti-parameters.md` documents every Nemo quantitative-trait parameter and how it behaves in MetaIBM4Nemo. `example1` compares four species — one per allele model — from genotype to phenotype. `example2` models a mainland colonizing four islands, comparing asexual vs. sexual adaptation and custom founder genetics. |
| `disp-examples/` | `USER-MANUAL-disp-parameters.md` documents Nemo's dispersal-trait parameters. `example1` shows how to give a species `fdisp` / `mdisp` traits, read their values, and let them drive dispersal. |
| `ALL-Traits-examples/` | `user-mannual-read-trait.md` and `example1` show how to read trait values and raw alleles across all seven supported trait types for a single individual. |
| `ntrl-examples/ntrl-Fstat/` | `USER-MANNUAL-ntrl-F-statistics.md` explains every F-statistic and its API; `MATH-TUTORIAL-ntrl-F-statistics.md` gives the underlying formulas. `example1`–`example5` walk through neutral-marker parameters, reading F-statistics, drift vs. migration, habitats nested within patches, and sexual vs. asexual reproduction. |

### `test/`

Standalone test scripts that can be run directly with `python`. Most subfolders include a report (`TEST_REPORT.md` or `test_report.md`) summarizing test results and run commands:

- `nemo-indfactory/`, `nemoback-habitat/`, `nemoback-patch/`, `nemoback-metacommunity/`, `nemoback-extension/` — Core tests for Nemo-backed individuals across every spatial level and the global habitat network.
- `nemoback-make-clone-copy/`, `nemoback-quanti-init-freq/`, `individual-nemo-trait-reader/`, `nemoback-traits/`, `test-nemoback-habitat/` — Targeted tests for cloning/copying, `quanti_init_freq`, trait readers, dispersal traits, neutral-marker F-statistics, and selection without quantitative traits.
- `metaibm-nemo-run/simulate.py` — Full end-to-end runs of the classic models from `experiments/` (`model`, `sloss`, `grfe`, `disturbance`) powered by Nemo-backed individuals.
- `metaibm-nemo-bench/` — Performance benchmarks comparing MetaIBM4Nemo against pure-Python MetaIBM.
- `test_simulator_user_freedom_and_contracts.py`, `lecacy_v3.1.0-v3.3.0/`, `lecacy_v3.3.1/` — Legacy tests carried over from MetaIBM v3.

### `experiments/` and `playgrounds/`

Legacy model scripts carried over from MetaIBM v3.4.3. They still call the old `meta_initialize(traits_num, ...)` signature and will raise a `TypeError` (the same applies to any `simulator` schedule that invokes `meta_initialize`). To run these models on the Nemo backend today, use `test/metaibm-nemo-run/simulate.py` instead.

### `docs-users/` and `docs-developer/`

User manual, quick start, release notes, and per-class API reference carried over from pure-Python MetaIBM v3.4.3. They remain helpful for MetaIBM's spatial and ecological APIs; for everything related to Nemo genetics and traits, refer to the manuals in `examples/`.

---

## From MetaIBM to MetaIBM4Nemo

MetaIBM4Nemo starts from MetaIBM v3.4.3 ([JianhaoLin1228/MetaIBM](https://github.com/JianhaoLin1228/MetaIBM), where the pure-Python version history stays) and replaces its Python genetics engine with Nemo. Core classes (`habitat`, `patch`, `metacommunity`) keep the same names and ecological life-cycle methods, so updating an existing MetaIBM script mainly involves five changes:

1. **Create species factories first.** Build one `indfactory` per species and pass them as a dict `{species_id: indfactory}` to `meta_initialize(indfactories, species_2_phenotype_ls, reproduce_mode)`, replacing the old `traits_num`, `pheno_names_ls`, `pheno_var_ls`, and `geno_len_ls` arguments.
2. **Create individuals through `indfactory`.** Individuals are no longer instantiated via `individual(...)`, and the old `random_init_indi()` and `mutation()` methods have been removed.
3. **Configure mutation and environmental variance in Nemo.** Reproduction methods no longer take `mutation_rate` or `pheno_var_ls` — set those in each species' Nemo parameters instead.
4. **Assign each habitat a unique `global_index`.** Every habitat needs its own `global_index` (defaults to `0`).
5. **Clean up at the end of a run.** Clear all remaining microsite individuals and call `purge_recycling_pool()` on each `indfactory` to release Nemo's C++ memory.

---

## License

MetaIBM4Nemo is distributed under a **source-available academic and non-commercial research license** (see `LICENSE.md`):

- **Free** for academic, educational, and non-commercial research use
- **Paid commercial license required** for any commercial or for-profit use

For commercial licensing inquiries, please contact the author. Nemo and `pynemo` are distributed under the GNU General Public License v3 (GPL-3.0).

## Citation

If you use MetaIBM4Nemo in academic work, please cite both **MetaIBM** and **Nemo**:

- Lin, J.-H., Quan, Y.-J., & Han, B.-P. (2024). MetaIBM: A Python-based library for individual-based modelling of eco-evolutionary dynamics in spatial-explicit metacommunities. *Ecological Modelling*, 492, 110730. https://doi.org/10.1016/j.ecolmodel.2024.110730 ([ScienceDirect](https://www.sciencedirect.com/science/article/pii/S0304380024001182))
- Guillaume, F., & Rougemont, J. (2006). Nemo: an evolutionary and population genetics programming framework. *Bioinformatics*, 22(20), 2556–2557. https://doi.org/10.1093/bioinformatics/btl415
