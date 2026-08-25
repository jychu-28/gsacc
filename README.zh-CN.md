# gsacc — Genomic Selection Accuracy

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.8+](https://img.shields.io/badge/python-3.8+-blue.svg)](pyproject.toml)

[English](README.md) | [中文](README.zh-CN.md)

基于 HIBLUP 的基因组选择（GBLUP）交叉验证预测准确性评估工具。对一组性状 × 一组 GRM（基因组关系矩阵）组合，执行重复 K 折交叉验证，以测试集 GEBV 与观测表型的 Pearson 相关系数作为预测准确性。

支持**多随机效应模型**：`--xrm` 传入多个 GRM 时，HIBLUP 拟合 `y = mu + g1 + g2 + ... + e`（每个随机效应各自一个 GRM），GEBV = 各随机效应效应值之和——即 SNP + INDEL (+ SV) 多变异集联合预测。

## 安装

```bash
cd gsacc
pip install .            # 或开发模式: pip install -e .
```

依赖：Python ≥ 3.8、numpy、pandas、matplotlib。
**外部依赖**：[HIBLUP](https://www.hiblup.com)（≥1.6）。定位顺序：`--bin` 参数 → `$GSACC_HIBLUP` → `$HIBLUP` → `PATH`。

```bash
export GSACC_HIBLUP=/home/jychu/soft/bin/hiblup   # 一次性配置
```

## 流程总览

```
prep-pheno ──► make-grm ──► cv ──► summarize ──► plot
(表型OLS校正)   (构建GRM)   (K折CV)   (汇总表格)    (箱线图)
```

所有命令的输入输出布局默认在 `./gsacc_out/` 下，可用 `--out` 改变。

---

## 1. gsacc prep-pheno — 表型固定效应校正

**输入**：每个性状一个制表符分隔文件（带表头，每行一个体）。必需列：ID 列、性状值列；协变量列由 `--dcovar`（离散）/`--qcovar`（连续）指定列名。含缺失值的行被剔除（计数会打印）。

**模型**：`trait ~ 1 + dummy(离散协变量, drop_first) + 连续协变量`；方差≈0 的设计列被删除；`corrected = 残差 + 总平均`。

**输出**：`<out>/<性状名>.txt`，两列 `ID<TAB>corrected`，6 位小数。性状名 = 输入文件名去扩展名。

```bash
gsacc prep-pheno \
  --pheno-dir raw_phe/ \
  --id-col id --trait-col trait \
  --dcovar strain,stage,parity,born_season \
  --qcovar age,pc1,pc2,pc3,pc4,pc5 \
  --out gsacc_out/pheno
```

## 2. gsacc make-grm — 构建基因组关系矩阵

**输入**：PLINK 二进制文件集（`.bed/.bim/.fam`），格式 `[NAME=]前缀`，可重复。`NAME` 默认取前缀的 basename，之后作为 GRM 的 stem 被 `cv --xrm` 引用。

**执行**：`hiblup --make-xrm --code-method 1 --bfile <前缀> --thread N --step 10000 --out <out>/<NAME>.GRM`

**输出**：`<out-dir>/<NAME>.GRM.GA.bin` + `.GA.id` + `.GRM.log` 三件套。

```bash
gsacc make-grm \
  --bfile vg_snp=genotype/vg_pig667.glnexus.snp.chr1_18X \
          vg_indel=genotype/vg_pig667.glnexus.indel.chr1_18X.XY \
          vg_sv=genotype/vg_pig667.sv.chr1_18X.XY \
  --threads 10 \
  --out-dir gsacc_out/grm
```

## 3. gsacc cv — 交叉验证 GBLUP（核心）

**输入**：
- `--pheno`/`--pheno-dir`：prep-pheno 输出的两列表型文件
- `--grm-dir` + `--xrm`：GRM 所在目录 + GRM stem。**每个 `--xrm` 是一个模型**，逗号分隔多个 stem 即多随机效应模型

**逻辑**：每个重复 `rep` 用种子 `seed_base + rep` 随机划分 K 折；每折把测试集表型置 NA，HIBLUP 拟合模型；`GEBV = .rand 中全部随机效应列之和`；该折准确性 = 测试集 GEBV 与观测值的 Pearson r。共 `n_rep × n_fold` 个 r。

**输出**：每 cell 一个目录 `<out>/<性状>/<GRM组合名>/`（组合名 = stem 用 `-` 连接）：
| 文件 | 内容 |
|---|---|
| `all_correlations.txt` | `file<TAB>r`，每折一行（repN_foldK） |
| `mean_accuracy.txt` | trait / xrmset / n_rep / n_fold / n_valid / mean_r / sd / se |
| `pheno_repN_foldK.txt` | 每折的掩蔽表型文件 |
| `repN/foldK.*` | HIBLUP 原始输出（.rand/.beta/.vars 等） |
| `cell.log` | 每条 hiblup 命令行与返回码（溯源） |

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

`--jobs` 个 cell 并行，每个 cell 内部 hiblup 用 `--threads` 线程（总 CPU ≈ jobs × threads）。`--resume` 复用已有的 `.rand` 只补缺失折；`--force` 清空重跑。

## 4. gsacc summarize — 汇总

**输入**：一个或多个 `--cv-dir`（cv 输出目录；通配符也匹配旧脚本的 `all_50_correlations.txt`）；可选数据集元数据 TSV。

**输出**：
| 文件 | 内容 |
|---|---|
| `<prefix>_long.tsv` | trait / dataset / ds_type / var_type / r（每折一行） |
| `<prefix>_summary.tsv` | 每性状×数据集的 mean / median / std / se / min / max / count / `mean ± SE` / `mean ± SD` |
| `<prefix>_mean_se_table.tsv` | 宽表：性状 × 数据集，单元格 `0.475 ± 0.015` |

```bash
gsacc summarize --cv-dir gsacc_out/cv --datasets datasets.tsv --out gsacc_out/summary
```

## 5. gsacc plot — 绘图

**输入**：summarize 的 long 表 + 可选元数据 TSV。

**输出**：每性状一个 panel 的箱线图+散点网格（PNG 300 dpi + SVG）。颜色按 `ds_type`、标记按 `var_type`。

```bash
gsacc plot --long gsacc_out/summary/gs_long.tsv --datasets datasets.tsv --out gsacc_out/plots
```

---

## 数据集元数据 TSV（可选）

供 summarize/plot 使用；只有 `dataset` 列必填（须与 cv 的 GRM 组合名一致），其余列缺省时自动分配。

```
#dataset	ds_type	var_type	label	color	marker	order
bwa_snp	bwa	SNP	bwa SNP	#52B4CD	o	1
vg_snp-vg_indel-vg_sv	vg	SNP+INDEL+SV	vg SNP+INDEL+SV	#159C84	v	8
```

- `ds_type` → 颜色分组；`var_type` → 散点标记；`label` → 图例文字；`order` → panel 内 x 位置与图例顺序

完整示例见 `examples/datasets.tsv`。

## 可复现性

默认参数（`--n-rep 10 --n-fold 5 --seed-base 100`）与发表分析一致：折种子 = `seed_base + rep`，同参数重跑得到相同折划分。HIBLUP 多线程浮点求和顺序可能使第 6 位有效数字有 ±1 波动，属正常现象（已验证：相同输入连续两次运行与 gsacc 输出一致）。

## 完整示例

```bash
export GSACC_HIBLUP=/home/jychu/soft/bin/hiblup

# 1. 表型校正（23 代谢物）
gsacc prep-pheno --pheno-dir raw_phe/ \
  --dcovar strain,stage,parity,born_season --qcovar age,pc1,pc2,pc3,pc4,pc5 \
  --out gsacc_out/pheno

# 2. GRM（5 个变异集）
gsacc make-grm --bfile bwa_snp=bwa/snp.chr1_18X bwa_indel=bwa/indel.chr1_18X.XY \
               vg_snp=vg/snp.chr1_18X vg_indel=vg/indel.chr1_18X.XY vg_sv=vg/sv.chr1_18X.XY \
  --threads 10 --out-dir gsacc_out/grm

# 3. CV：23 性状 × 8 模型（5 单 GRM + 3 多 GRM）
gsacc cv --pheno-dir gsacc_out/pheno --grm-dir gsacc_out/grm \
  --xrm bwa_snp --xrm bwa_indel --xrm vg_snp --xrm vg_indel --xrm vg_sv \
  --xrm bwa_snp,bwa_indel --xrm vg_snp,vg_indel --xrm vg_snp,vg_indel,vg_sv \
  --jobs 10 --threads 4 --out gsacc_out/cv

# 4-5. 汇总 + 绘图
gsacc summarize --cv-dir gsacc_out/cv --datasets examples/datasets.tsv --out gsacc_out/summary
gsacc plot --long gsacc_out/summary/gs_long.tsv --datasets examples/datasets.tsv --out gsacc_out/plots
```

## 与原始脚本的区别

- 结果文件命名：`all_correlations.txt`（原 `all_50_correlations.txt`）；`mean_accuracy.txt` 键 `trait`/`xrmset`（原 `metabolite`/`combo`）。summarize 的通配符两者都读，旧目录无需改动即可汇总。
- 并行从 SLURM array 改为本地 `multiprocessing`（`--jobs`）。
- 已回归验证：gsacc 重跑 `(AA389, vg_snp)` 与 `(AA389, vg_snp+vg_indel+vg_sv)` 的 mean_r 与原始结果一致（0.469412 / 0.478316）；对全研究旧目录 summarize 得到的宽表与已发表表格 23 个性状 max|diff| = 0。

## 许可

[MIT](LICENSE)
