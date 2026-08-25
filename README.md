# gsacc — Genomic Selection Accuracy

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.8+](https://img.shields.io/badge/python-3.8+-blue.svg)](pyproject.toml)

[English](README.md) | [中文](README.zh-CN.md)

A command-line tool for evaluating genomic selection accuracy via
cross-validated GBLUP with [HIBLUP](https://www.hiblup.com). For every
(trait × GRM-set) combination it runs repeated K-fold cross-validation and
reports the prediction accuracy as the Pearson correlation between GEBVs
and observed phenotypes in the test set.

**Multi-random-effect models are supported**: pass several GRMs to `--xrm`
and HIBLUP fits `y = mu + g1 + g2 + ... + e`, where each random effect has
its own genomic relationship matrix; the GEBV is the sum of all random
effects — i.e. joint prediction from SNP + INDEL (+ SV) variant sets.

## Installation

```bash
git clone https://github.com/jychu-28/gsacc.git
cd gsacc
pip install .            # or for development: pip install -e .
```

Dependencies: Python ≥ 3.8, numpy, pandas, matplotlib.
**External requirement**: [HIBLUP](https://www.hiblup.com) (≥ 1.6). It is
located via (in order): the `--bin` flag, `$GSACC_HIBLUP`, `$HIBLUP`,
or `PATH`.

```bash
export GSACC_HIBLUP=/path/to/hiblup   # set once
```

## Pipeline overview

```
prep-pheno ──► make-grm ──► cv ──► summarize ──► plot
(OLS-correct     (build       (K-fold  (summary       (boxplot +
 phenotypes)      GRMs)        CV)      tables)        scatter)
```

All commands write under `./gsacc_out/` by default; change with `--out`.

---

## 1. `gsacc prep-pheno` — correct phenotypes for fixed effects

**Input**: one tab-delimited file per trait (header row, one row per
individual). Required columns: the ID column and the trait column;
covariate columns are named via `--dcovar` (discrete) / `--qcovar`
(continuous). Rows with missing values are dropped (count is reported).

**Model**: `trait ~ 1 + dummy(discrete covariates, drop_first) + continuous
covariates`; design columns with (near-)zero variance are dropped;
`corrected = residual + grand mean`.

**Output**: `<out>/<trait>.txt`, two columns `ID<TAB>corrected`, 6 decimals.
The trait name is the input filename without extension.

```bash
gsacc prep-pheno \
  --pheno-dir raw_phe/ \
  --id-col id --trait-col trait \
  --dcovar strain,stage,parity,born_season \
  --qcovar age,pc1,pc2,pc3,pc4,pc5 \
  --out gsacc_out/pheno
```

## 2. `gsacc make-grm` — build genomic relationship matrices

**Input**: PLINK binary filesets (`.bed/.bim/.fam`), passed as
`[NAME=]prefix` (repeatable). `NAME` defaults to the basename of the prefix
and becomes the GRM stem later referenced by `cv --xrm`.

**Command run**: `hiblup --make-xrm --code-method 1 --bfile <prefix>
--thread N --step 10000 --out <out-dir>/<NAME>.GRM`

**Output**: the triplet `<out-dir>/<NAME>.GRM.GA.bin`, `.GA.id`, `.GRM.log`.

```bash
gsacc make-grm \
  --bfile vg_snp=geno/vg.snp.chr1 \
          vg_indel=geno/vg.indel.chr1 \
          vg_sv=geno/vg.sv.chr1 \
  --threads 10 \
  --out-dir gsacc_out/grm
```

## 3. `gsacc cv` — cross-validated GBLUP accuracy (core)

**Input**:
- `--pheno` / `--pheno-dir`: the 2-column corrected phenotype files from
  `prep-pheno`
- `--grm-dir` + `--xrm`: the GRM directory and GRM stems. **Each `--xrm`
  occurrence is one model**; a comma-separated stem list denotes a
  multi-random-effect model.

**Logic**: each repetition `rep` assigns folds with seed `seed_base + rep`;
in each fold the test phenotypes are masked to NA and HIBLUP fits the
model; `GEBV = sum of all random-effect columns in .rand`; the fold
accuracy is the Pearson r between GEBV and observed phenotype over test
individuals only. This yields `n_rep × n_fold` correlations per cell.

**Output**: one directory per cell, `<out>/<trait>/<xrmset>/` (xrmset =
stems joined with `-`):

| File | Content |
|---|---|
| `all_correlations.txt` | `file<TAB>r`, one row per fold (`repN_foldK`) |
| `mean_accuracy.txt` | trait / xrmset / n_rep / n_fold / n_valid / mean_r / sd / se |
| `pheno_repN_foldK.txt` | the masked phenotype file per fold |
| `repN/foldK.*` | raw HIBLUP outputs (.rand / .beta / .vars ...) |
| `cell.log` | every hiblup command line + return code (provenance) |

```bash
gsacc cv \
  --pheno-dir gsacc_out/pheno \
  --grm-dir gsacc_out/grm \
  --xrm bwa_snp --xrm bwa_indel --xrm bwa_snp,bwa_indel \
  --xrm vg_snp --xrm vg_indel --xrm vg_sv \
  --xrm vg_snp,vg_indel --xrm vg_snp,vg_indel,vg_sv \
  --n-rep 10 --n-fold 5 --threads 4 --jobs 5 \
  --out gsacc_out/cv
```

`--jobs` cells run in parallel, each calling hiblup with `--threads`
(total CPU ≈ jobs × threads). `--resume` reuses existing `.rand` files and
only re-fits missing folds; `--force` wipes and reruns a cell.

## 4. `gsacc summarize` — summary tables

**Input**: one or more `--cv-dir` values (cv output directories; the glob
also matches the legacy filename `all_50_correlations.txt` from earlier
ad-hoc scripts); optional dataset metadata TSV.

**Output**:

| File | Content |
|---|---|
| `<prefix>_long.tsv` | trait / dataset / ds_type / var_type / r (one row per fold) |
| `<prefix>_summary.tsv` | per trait × dataset: mean / median / std / se / min / max / count / `mean ± SE` / `mean ± SD` |
| `<prefix>_mean_se_table.tsv` | wide table, traits × datasets, cells like `0.475 ± 0.015` |

```bash
gsacc summarize --cv-dir gsacc_out/cv --datasets datasets.tsv --out gsacc_out/summary
```

## 5. `gsacc plot` — figures

**Input**: the long table from `summarize` + optional metadata TSV.

**Output**: a boxplot + jittered-scatter grid with one panel per trait
(PNG at 300 dpi + SVG). Colors follow `ds_type`, markers follow `var_type`.

```bash
gsacc plot --long gsacc_out/summary/gs_long.tsv --datasets datasets.tsv --out gsacc_out/plots
```

---

## Dataset metadata TSV (optional)

Used by `summarize` / `plot`; only the `dataset` column is required (it must
match the xrmset label produced by `cv`), all other columns fall back to
automatic defaults.

```
#dataset	ds_type	var_type	label	color	marker	order
bwa_snp	bwa	SNP	bwa SNP	#52B4CD	o	1
vg_snp-vg_indel-vg_sv	vg	SNP+INDEL+SV	vg SNP+INDEL+SV	#159C84	v	8
```

- `ds_type` → color grouping; `var_type` → scatter marker; `label` → legend
  text; `order` → x-position within a panel and legend order

A complete example matching an 8-model study (5 single-GRM + 3 multi-GRM)
is provided in [`examples/datasets.tsv`](examples/datasets.tsv).

## Reproducibility

Default parameters (`--n-rep 10 --n-fold 5 --seed-base 100`) match the
reference analysis: the fold seed is `seed_base + rep`, so reruns with the
same parameters reproduce identical fold assignments. HIBLUP's
multi-threaded floating-point summation order may cause ±1 wobble in the
6th significant digit of `.rand` values across runs; this is expected
(verified: gsacc output is byte-identical to a direct hiblup invocation
with the same input in the same session).

## Citation

If you use gsacc in a publication, please cite
[HIBLUP](https://www.hiblup.com) (the underlying mixed-model engine) and
link to this repository:

> jychu-28. *gsacc: genomic selection accuracy via cross-validated GBLUP.*
> https://github.com/jychu-28/gsacc

## License

[MIT](LICENSE)
