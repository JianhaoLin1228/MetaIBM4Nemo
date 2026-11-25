# Reading the traits of an individual -- bilingual manual

The Chinese version is in the second half of this file.

```python
ind.get_trait_value(trait_key, **kwargs)              # the value Nemo stores for the trait
ind.get_trait_alleles(trait_key, method, **kwargs)    # the alleles behind that value
```

`ind` is a MetaIBM `individual` (e.g. from `make_founder()`, `make_offspring()`, `make_clone()`); `trait_key` must be one of its species' `trait_keys`.

## Arguments

| argument | values |
|---|---|
| `trait_key` | `'quant'`, `'ntrl'`, `'delet'`, `'dmi'`, `'fdisp'`, `'mdisp'`, `'wolb'` |
| `method` | `'get_allele'` = allele states; `'get_allele_value'` = allele values. Which one a trait takes: see the table below |
| `trait_dim` | `'quant'` only: the phenotype axis, 0 ... `quanti_traits` - 1 (default 0) |

## get_trait_value

| call | returns |
|---|---|
| `ind.get_trait_value('quant', trait_dim=d)` | float: phenotype P of axis d |
| `ind.get_trait_value('ntrl')` | `None`: Nemo stores no value |
| `ind.get_trait_value('delet')` | float: fitness W |
| `ind.get_trait_value('dmi')` | float: fitness W |
| `ind.get_trait_value('fdisp')` | float: dispersal rate expressed by females |
| `ind.get_trait_value('mdisp')` | float: dispersal rate expressed by males |
| `ind.get_trait_value('wolb')` | bool: infected or not |

## get_trait_alleles

| call | returns |
|---|---|
| `ind.get_trait_alleles('quant', 'get_allele', trait_dim=d)` | np.ndarray (loci, 2), int: allele states 0 / 1 |
| `ind.get_trait_alleles('quant', 'get_allele_value', trait_dim=d)` | np.ndarray (loci, 2), float: allele values |
| `ind.get_trait_alleles('ntrl', 'get_allele')` | np.ndarray (loci, 2), int: allele states 0 ... `ntrl_all` - 1 |
| `ind.get_trait_alleles('delet', 'get_allele')` | np.ndarray (loci, 2), int: allele states 0 / 1, 1 = deleterious |
| `ind.get_trait_alleles('dmi', 'get_allele')` | np.ndarray (loci, 2), int: allele states 0 / 1 |
| `ind.get_trait_alleles('fdisp', 'get_allele_value')` | np.ndarray (1, 2), float: allele values in [0, 1] |
| `ind.get_trait_alleles('mdisp', 'get_allele_value')` | np.ndarray (1, 2), float: allele values in [0, 1] |
| `ind.get_trait_alleles('wolb', 'get_allele')` | bool: the same as the value (no loci) |

A (loci, 2) array: row k = locus k + 1; column 0 = strand 0 (paternal), column 1 = strand 1 (maternal).
`fdisp` / `mdisp`: column 0 = maternal, column 1 = paternal.

## Notes

- `quant` with `quanti_allele_model continuous`: `'get_allele'` returns all 0; read `'get_allele_value'`.
- Founders carry only `dmi` allele 0 and no `wolb` infection: TODO - `dmi_init_freq`、`dmi_init_patch`（`dmi_init`）and `wolbachia_inoculum_size`、`wolbachia_inoculum_time`（`breed_wolbachia`）are not available in MetaIBM4Nemo for now; they need to be rebuilt in the future.
- Errors: a `trait_key` / `method` pair not in the tables -> `ValueError`; a trait the species does not carry -> `KeyError`; an individual already recycled -> `RuntimeError`.

Worked example: `example1/read-individual-traits.ipynb`.

---

# 读取个体性状 -- 中文版

```python
ind.get_trait_value(trait_key, **kwargs)              # Nemo 为该性状存的值
ind.get_trait_alleles(trait_key, method, **kwargs)    # 这个值背后的等位基因
```

`ind` 是 MetaIBM 的 `individual`（如 `make_founder()`、`make_offspring()`、`make_clone()` 的返回值）；`trait_key` 必须在该物种的 `trait_keys` 里。

## 参数

| 参数 | 取值 |
|---|---|
| `trait_key` | `'quant'`、`'ntrl'`、`'delet'`、`'dmi'`、`'fdisp'`、`'mdisp'`、`'wolb'` |
| `method` | `'get_allele'` = 等位基因状态；`'get_allele_value'` = 等位基因值。每个性状用哪个，见下表 |
| `trait_dim` | 仅 `'quant'`：表型轴，0 ... `quanti_traits` - 1（默认 0） |

## get_trait_value

| 写法 | 返回 |
|---|---|
| `ind.get_trait_value('quant', trait_dim=d)` | float：第 d 个轴的表型 P |
| `ind.get_trait_value('ntrl')` | `None`：Nemo 不存值 |
| `ind.get_trait_value('delet')` | float：适合度 W |
| `ind.get_trait_value('dmi')` | float：适合度 W |
| `ind.get_trait_value('fdisp')` | float：雌性表达的扩散率 |
| `ind.get_trait_value('mdisp')` | float：雄性表达的扩散率 |
| `ind.get_trait_value('wolb')` | bool：是否感染 |

## get_trait_alleles

| 写法 | 返回 |
|---|---|
| `ind.get_trait_alleles('quant', 'get_allele', trait_dim=d)` | np.ndarray (loci, 2)，int：等位基因状态 0 / 1 |
| `ind.get_trait_alleles('quant', 'get_allele_value', trait_dim=d)` | np.ndarray (loci, 2)，float：等位基因值 |
| `ind.get_trait_alleles('ntrl', 'get_allele')` | np.ndarray (loci, 2)，int：等位基因状态 0 ... `ntrl_all` - 1 |
| `ind.get_trait_alleles('delet', 'get_allele')` | np.ndarray (loci, 2)，int：等位基因状态 0 / 1，1 = 有害 |
| `ind.get_trait_alleles('dmi', 'get_allele')` | np.ndarray (loci, 2)，int：等位基因状态 0 / 1 |
| `ind.get_trait_alleles('fdisp', 'get_allele_value')` | np.ndarray (1, 2)，float：等位基因值，[0, 1] |
| `ind.get_trait_alleles('mdisp', 'get_allele_value')` | np.ndarray (1, 2)，float：等位基因值，[0, 1] |
| `ind.get_trait_alleles('wolb', 'get_allele')` | bool：与值相同（无位点） |

(loci, 2) 数组：第 k 行 = 第 k + 1 个位点；第 0 列 = 链 0（父源），第 1 列 = 链 1（母源）。
`fdisp` / `mdisp`：第 0 列 = 母源，第 1 列 = 父源。

## 注意

- `quant` 用 `quanti_allele_model continuous` 时，`'get_allele'` 全是 0，请读 `'get_allele_value'`。
- 奠基个体只带 `dmi` 等位基因 0、不感染 `wolb`：TODO - `dmi_init_freq`、`dmi_init_patch`（`dmi_init`）and `wolbachia_inoculum_size`、`wolbachia_inoculum_time`（`breed_wolbachia`）在 MetaIBM4Nemo 暂不可用，有待重建。
- 报错：表中没有的 `trait_key` / `method` 组合 -> `ValueError`；物种没有的性状 -> `KeyError`；已回收的个体 -> `RuntimeError`。

完整例子：`example1/read-individual-traits.ipynb`。
