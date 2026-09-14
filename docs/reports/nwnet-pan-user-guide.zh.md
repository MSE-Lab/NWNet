# NWNet `pan` 子命令使用说明

本文档详细介绍 `nwnet pan` 子命令的功能、输入格式、参数、核心算法（Core/SoftCore/Shell/Cloud 分类、稀释曲线与 Heaps 定律拟合等）、输出内容及使用示例，帮助用户对一组直系同源群（Orthogroups）结果进行泛基因组（Pan-genome）结构分析。

## 一、功能概述

`nwnet pan` 用于对**单组聚类（Orthogroups）结果**进行泛基因组结构分析，典型使用场景包括：

```text
1. 评估一批基因组（菌株/物种）的核心基因组（Core genome）与泛基因组（Pan genome）规模；
2. 判断该物种/类群的泛基因组是"开放"（Open）还是"封闭"（Closed）；
3. 识别每个基因组的特有（Private）基因/直系同源群，辅助表型-基因型关联分析；
4. 生成 Core/SoftCore/Shell/Cloud 分类表、直系同源群大小分布、基因存在/缺失热图等可视化图表，用于报告或论文插图。
```

命令注册在 `nwnet/parameters.py`（参数定义 `add_pan_arguments`）与 `nwnet/cli.py`（执行逻辑），核心算法与报告生成位于 `nwnet/pan/` 包：

```text
nwnet/pan/loader.py    输入文件解析、基因组归属推断/映射
nwnet/pan/stats.py     Core/SoftCore/Shell/Cloud 分类、单拷贝核心、基因组级统计、大小分布
nwnet/pan/curve.py     稀释曲线（Rarefaction Curve）计算 + Heaps 定律拟合
nwnet/pan/plot.py      稀释曲线图、分类饼图/柱状图、大小分布图、存在/缺失热图、Private 基因柱状图、PCA/MDS 散点图
nwnet/pan/ordination.py PCA（主成分分析）与经典 MDS/PCoA，基于基因存在/缺失矩阵对基因组做降维聚类
nwnet/pan/report.py    终端摘要 / Markdown 报告 / JSON / CSV / TSV 导出
```

## 二、命令行用法

```bash
nwnet pan \
    -i path/to/orthofinder_result \
    -o ./pan_report
```

### 参数说明

| 参数 | 简写 | 是否必需 | 默认值 | 说明 |
| :--- | :--- | :--- | :--- | :--- |
| `--input` | `-i` | 是 | - | 直系同源群结果的路径（文件或目录，见下文格式说明） |
| `--output-dir` | `-o` | 是 | - | 分析报告输出目录（`report.md`、`summary.json`、csv/tsv 文件与 `plots/`） |
| `--format` | - | 否 | `auto` | 输入文件格式，可选 `auto`/`txt`/`nwnet_txt`/`orthofinder_tsv`/`two_column_tsv` |
| `--genome-map` | - | 否 | `None` | 显式提供 `gene_id -> genome` 两列 TSV，覆盖自动推断的基因组归属 |
| `--genome-delimiter` | - | 否 | `_` | 未提供 `--genome-map` 时，从基因 ID 前缀推断基因组名所用的分隔符（对 `orthofinder_tsv` 格式无效，该格式直接用列名作为基因组名） |
| `--core-threshold` | - | 否 | `0.99` | 判定 Core 分类所需的最小基因组存在比例 |
| `--softcore-threshold` | - | 否 | `0.95` | 判定 SoftCore 分类所需的最小基因组存在比例 |
| `--shell-threshold` | - | 否 | `0.15` | 判定 Shell 分类所需的最小基因组存在比例（低于此值归为 Cloud） |
| `--curve-permutations` | - | 否 | `100` | 计算稀释曲线时随机打乱基因组加入顺序的重复次数 |
| `--seed` | - | 否 | `42` | 稀释曲线抽样与热图子采样使用的随机种子 |
| `--fit-heaps` / `--no-fit-heaps` | - | 否 | `True` | 是否对稀释曲线拟合 Heaps 定律以判断泛基因组开放/封闭 |
| `--fit-core-decay` / `--no-fit-core-decay` | - | 否 | `True` | 是否对 Core-genome 收缩曲线拟合指数衰减（饱和）模型，估计核心基因组的渐近规模 |
| `--bootstrap-saturation` / `--no-bootstrap-saturation` | - | 否 | `True` | 是否通过对稀释曲线置换样本进行 bootstrap 重采样，估计 Heaps 拟合参数、外推泛基因组规模及渐近核心基因组规模的置信区间 |
| `--bootstrap-n` | - | 否 | `200` | bootstrap 重采样次数（设为 `0` 可关闭该估计） |
| `--extrapolation-factor` | - | 否 | `2.0` | 外推泛基因组规模时相对当前基因组数量的倍数（如 `2.0` 表示外推到 2 倍基因组数量时的预测规模） |
| `--pca` / `--no-pca` | - | 否 | `True` | 是否对基因存在/缺失矩阵做 PCA，以基因组为样本、直系同源群为特征，用于观察基因内容层面的基因组聚类/分群 |
| `--mds` / `--no-mds` | - | 否 | `True` | 是否对基因组间距离做经典 MDS/PCoA 聚类分析 |
| `--ordination-components` | - | 否 | `2` | PCA/MDS 保留的主成分/坐标轴数量 |
| `--mds-metric` | - | 否 | `jaccard` | MDS/PCoA 使用的基因组间距离度量，可选 `jaccard`/`hamming` |
| `--heatmap-sample-frac` | - | 否 | `0.2` | 存在/缺失热图中 Shell/Cloud 直系同源群的随机抽样比例 |
| `--heatmap-core-cap` | - | 否 | `None`（不限制） | 热图中展示的 Core/SoftCore 直系同源群数量上限（超出则随机抽样） |
| `--plots` | - | 否 | `all` | 生成哪些图表：`all`、`none`，或 `curve,pie,freq,heatmap,private,pca,mds` 的逗号分隔子集 |
| `--plot-format` | - | 否 | `png` | 图表输出格式，可选 `png`/`pdf`/`svg` |
| `--force` | `-f` | 否 | `False` | 若输出目录已存在且非空，是否强制覆盖 |

> 校验规则：`1.0 >= --core-threshold >= --softcore-threshold >= --shell-threshold >= 0.0` 必须成立，否则命令会报错退出。

## 三、支持的输入格式

`-i` 既可以直接指定文件，也可以指定一个目录，程序会通过 `nwnet/compare/loader.py` 中的 `resolve_cluster_file` 按以下优先级自动探测标准文件（与 `compare` 子命令共用同一套解析逻辑）：

```text
<dir>/Orthogroups/Orthogroups.txt
<dir>/Orthogroups/Orthogroups.tsv
<dir>/Orthogroups.txt
<dir>/Orthogroups.tsv
<dir>/clusters.tsv
<dir>/clusters.txt
```

支持三种具体格式（`--format auto` 时通过 `detect_file_format` 自动识别）：

1. **NWNet / MCL 列表格式**（`txt` / `nwnet_txt`）：每行 `簇ID: 基因1 基因2 ...`；
2. **OrthoFinder 矩阵格式**（`orthofinder_tsv`）：带表头 TSV，首列为簇 ID，其余每列对应一个基因组，单元格内基因用逗号分隔；
3. **通用两列映射格式**（`two_column_tsv`）：`gene_id <TAB> cluster_id`（或反过来，自动判断）。

三种格式的具体示例与 `compare` 子命令完全一致，详见《`nwnet-compare-user-guide.zh.md`》第三节。

## 四、基因组归属推断（Gene-to-Genome Mapping）

`pan` 分析需要知道每个基因属于哪个基因组，才能计算存在/缺失矩阵。`nwnet/pan/loader.py` 按以下优先级确定归属关系（`load_pan_input`）：

1. **显式映射（`--genome-map`）**：提供 `gene_id <TAB> genome` 两列 TSV，若映射未覆盖聚类文件中的全部基因则报错，并提示缺失基因样例；
2. **OrthoFinder 矩阵格式自动推断**：当输入本身是 `orthofinder_tsv`/`matrix_tsv` 格式时，直接从表头列名解析每个基因所属的基因组（`infer_genome_from_orthofinder_tsv`），无需额外参数；
3. **基因 ID 前缀推断（默认，`--genome-delimiter`）**：取基因 ID 在分隔符（默认 `_`）之前的前缀作为基因组名（`infer_genome_from_gene_ids`）。为提高鲁棒性，程序会在用户指定的分隔符与常见候选（`|`、`_`）之间自动挑选**能产生介于 1 和基因总数之间的合理前缀分组数**的分隔符（`_pick_best_delimiter`）。
   - 若推断结果只有 1 个基因组，或基因组数量等于基因总数（说明分隔符选择有误），会直接报错并提示改用 `--genome-map` 或调整 `--genome-delimiter`。

## 五、核心算法详解

### 1. 直系同源群分类（Core / SoftCore / Shell / Cloud）

核心逻辑位于 `nwnet/pan/stats.py`：

- 先构建**存在矩阵** `presence_matrix[cluster_id][genome] = 该基因组在该簇中的基因数`（`build_presence_matrix`）；
- 对每个簇计算**存在比例** `ratio = 出现该簇的基因组数 / 基因组总数`，并按阈值分类（`classify_clusters`）：

| 类别 | 判定条件（默认阈值） |
| :--- | :--- |
| Core | `ratio >= core_threshold`（默认 `0.99`） |
| SoftCore | `softcore_threshold <= ratio < core_threshold`（默认 `0.95`） |
| Shell | `shell_threshold <= ratio < softcore_threshold`（默认 `0.15`） |
| Cloud | `ratio < shell_threshold` |

- **单拷贝核心（Single-copy Core）**：在 Core 簇中进一步筛选出所有基因组均**恰好 1 份拷贝**的簇（`find_single_copy_core`），常用于构建物种树/核心基因组进化分析；
- **直系同源群大小分布**：按簇内基因数量分箱统计（`1(singleton)`、`2-5`、`6-20`、`21-100`、`>100`），并单独统计 singleton（大小为 1）的数量（`compute_size_distribution`）。

### 2. 基因组级统计（Genome-level Statistics）

`compute_genome_stats` 针对每个基因组计算：

```text
total_genes         该基因组的总基因数
orthogroup_count    该基因组参与的直系同源群总数
private_genes       仅在该基因组中出现的簇（该簇只含 1 个基因组）里的基因数
private_orthogroups 仅在该基因组中出现的簇（Private OG）数量
```

### 3. 稀释曲线（Rarefaction Curve）与 Heaps 定律拟合

核心逻辑位于 `nwnet/pan/curve.py`（`compute_rarefaction_curve` / `fit_heaps_law`）：

- 对基因组顺序做 `--curve-permutations`（默认 100）次随机打乱，每次按打乱后的顺序依次"加入"基因组，累积统计：
  - **Pan-genome 曲线**：累计出现过的直系同源群数量（并集，随基因组数量单调不减）；
  - **Core-genome 曲线**：截至当前所有已加入基因组共有的直系同源群数量（交集，随基因组数量单调不增）；
- 对每个基因组数量 `N`（1..总数）分别取所有重复实验的均值与标准差，得到 `pan_mean/pan_std/core_mean/core_std`；同时保留每次置换实验的完整轨迹（`pan_trajectories`/`core_trajectories`），供后续 bootstrap 置信区间估计使用；
- **Heaps 定律拟合**：对 `pan_mean` 曲线在对数-对数空间做最小二乘线性回归，拟合模型 `pan_size(N) = kappa * N^gamma`：
  - `gamma > ~0.05`：泛基因组判定为**开放（Open）**，即随着基因组数量增加会持续发现新的基因家族；
  - `gamma` 接近 `0`：判定为**封闭（Closed）**，新增基因组基本不再贡献新的直系同源群；
  - 同时报告 `R²` 拟合优度。

### 4. Core-genome 收缩曲线拟合（饱和模型，`--fit-core-decay`）

除 Heaps 定律外，`nwnet/pan/curve.py` 的 `fit_core_genome_decay` 还对 `core_mean` 曲线拟合**指数衰减（饱和）模型**：

```text
core_size(N) = core_inf + amplitude * exp(-alpha * (N - 1))
```

- `core_inf`：核心基因组的**渐近（饱和）规模**估计值，即基因组数量趋于无穷时核心基因组预期收缩到的大小；
- `amplitude`：初始核心基因组规模与渐近规模的差值；
- `alpha`：收缩速率，越大表示核心基因组随基因组数量增加收缩得越快；
- 拟合方式：对固定 `alpha`，模型退化为关于 `core_inf` 和 `amplitude` 的线性回归（`x = exp(-alpha*(N-1))`），因此程序对 `alpha` 做对数网格粗搜索 + 局部三分法精细化搜索，选取残差平方和最小的解，全程仅依赖标准库（不引入 SciPy 依赖）。

### 5. 饱和度与置信区间估计（Bootstrap，`--bootstrap-saturation`）

为评估 Heaps 拟合与 Core 收缩拟合的稳健性，`nwnet/pan/curve.py` 的 `bootstrap_saturation_estimate` 对稀释曲线的 `--curve-permutations` 次置换轨迹做**有放回重采样**（`--bootstrap-n` 次，默认 200 次）：

- 每次重采样：从全部置换轨迹中有放回抽取与原样本量相同的置换次数，取均值得到一条 bootstrap 复现的 Pan/Core 曲线；
- 对每条复现曲线分别重新拟合 Heaps 定律与 Core 收缩模型，收集 `gamma`、`kappa`、外推泛基因组规模（在 `--extrapolation-factor`（默认 2.0）倍当前基因组数量处）以及渐近核心基因组规模 `core_inf` 的分布；
- 取分布的 2.5%/97.5% 分位数作为 95% 置信区间，从而给出：
  - Heaps `gamma`/`kappa` 的置信区间（反映泛基因组开放性判断的稳健程度）；
  - 外推基因组数量下泛基因组规模的点估计与置信区间；
  - 渐近核心基因组规模的点估计与置信区间。

> 设置 `--bootstrap-n 0` 或 `--no-bootstrap-saturation` 可关闭该估计以节省计算时间（大数据集 + 较大 `--bootstrap-n` 时耗时会明显增加）。

### 6. 基因组聚类：PCA 与 MDS/PCoA（`--pca` / `--mds`）

除了曲线类分析外，`nwnet/pan/ordination.py` 还提供了基于**基因存在/缺失矩阵**（而非序列相似度）的基因组聚类分析，用于从“基因内容”角度观察基因组间的相似性和分群：

- **数据构建**：`build_genome_presence_vectors` 将 `presence_matrix` 转换为一个 `n_genomes x n_clusters` 的 0/1 矩阵，每行代表一个基因组在所有直系同源群上的存在/缺失向量；
- **PCA（`compute_pca`）**：对该矩阵做列均值中心化后，使用 SVD 分解（数值上等价于对协方差矩阵做特征分解，但避免显式构造较大的特征-特征矩阵）得到主成分坐标与每个主成分的方差解释率，保留前 `--ordination-components`（默认 2）个主成分；
- **MDS/PCoA（`compute_mds`）**：先计算基因组两两之间的距离矩阵（`--mds-metric`，默认 `jaccard`：`1 - 交集/并集`；也可选 `hamming`：存在/缺失不一致的直系同源群比例），再对距离矩阵的平方做双中心化（Gower 变换）并做特征分解，得到经典 MDS 坐标及各坐标轴对应的解释比例；
- 两者均只依赖 `numpy`（已是项目现有依赖），不引入额外的第三方库；
- 结果既写入终端摘要与 `report.md`（含各基因组在前几个主成分/坐标轴上的坐标表），也写入 `summary.json`（`pca`/`mds` 字段），并生成散点图 `plots/pca_scatter.<fmt>`、`plots/mds_scatter.<fmt>`（每个点标注基因组名，坐标轴标题显示对应的方差解释率）；
- 若基因组数少于 2 或没有任何直系同源群，会返回 `None` 并在报告中跳过该部分；使用 `--no-pca`/`--no-mds` 可分别关闭。

> PCA/MDS 关注的是“有哪些基因”这一存在/缺失模式上的相似性，与基于序列比对构建的系统发育树是互补而非替代关系；若需要更严格的系统发育分析（如基于核心基因 SNP 或多基因联合建树），建议使用专门的系统发育子程序（后续单独提供）。

## 六、输出内容

### 1. 终端摘要（始终打印）

```text
==================== Pan-genome Analysis Summary ====================
Dataset (Orthogroups): 149,437 genes across 8,545 orthogroups, 12 genomes

[Orthogroup Category Distribution]
  Core (>= 99%):       3,214 (37.6%)
  SoftCore (>= 95%):   612 (7.2%)
  Shell (>= 15%):      2,548 (29.8%)
  Cloud (< 15%):       2,171 (25.4%)
  Single-copy Core OGs:          2,987
  Singleton OGs (size = 1):      1,340

[Orthogroup Size Distribution]
  1 (singleton)    1,340
  2-5              3,102
  6-20             2,455
  21-100           1,398
  >100             250

[Pan-genome Openness (Heaps' Law fit)]
  kappa = 3521.480, gamma = 0.2137, R^2 = 0.9856
  Pan-genome appears to be: OPEN

[Core-genome Depletion Curve Fit]
  core_size(N) = 2890.3 + 1204.1 * exp(-0.1823 * (N-1)), R^2 = 0.9912
  Estimated asymptotic (saturated) core genome size: ~2890 orthogroups

[Saturation Estimate (bootstrap, n=200)]
  gamma 95% CI: [0.1980, 0.2295] (mean 0.2138)
  Predicted pan-genome size at N=24 (x2 genomes): 9875 (95% CI: [9312, 10420])
  Asymptotic core genome size: 2888 (95% CI: [2801, 2967])

[PCA of Gene Presence/Absence Matrix]
  Components: 2
  Explained variance ratio: 42.3%, 18.7%

[MDS of Gene Presence/Absence Matrix]
  Components: 2, distance=jaccard
  Explained variance ratio: 55.1%, 15.2%

[Top Genomes by Private Gene Count]
  GenomeA              private_genes=482  private_OGs=210
  ...
=======================================================================
```

### 2. 详细报告文件（写入 `-o/--output-dir`）

| 文件 | 内容 |
| :--- | :--- |
| `report.md` | 完整 Markdown 报告：概览、分类分布表、大小分布表、Heaps 定律拟合结果、基因组级统计表、图表说明 |
| `summary.json` | 结构化摘要（数据集信息、阈值、分类计数、单拷贝核心数、singleton 数、大小分布、每基因组统计、Heaps 拟合参数 `heaps_fit`、Core 收缩拟合参数 `core_genome_fit`、饱和度置信区间 `saturation_estimate`、PCA 结果 `pca`、MDS 结果 `mds`），便于脚本自动化解析 |
| `gene_presence_absence.csv` | 完整存在/缺失矩阵：`Orthogroup, Category, <各基因组基因数...>` |
| `private_genes_per_genome.tsv` | 每个基因组的 `total_genes/orthogroup_count/private_genes/private_orthogroups`，按 `private_genes` 降序排列 |
| `plots/rarefaction_curve.<fmt>` | 稀释曲线图：Pan-genome 与 Core-genome 曲线（含标准差阴影区间）、Heaps 定律拟合虚线，以及 Core-genome 指数衰减拟合虚线（含渐近值水平参考线） |
| `plots/pan_categories.<fmt>` | Core/SoftCore/Shell/Cloud 分类饼图 + 柱状图 |
| `plots/og_size_distribution.<fmt>` | 直系同源群大小分布柱状图 |
| `plots/presence_heatmap.<fmt>` | 基因存在/缺失热图，按 `Core -> SoftCore -> Shell -> Cloud` 排序，Shell/Cloud 按 `--heatmap-sample-frac` 抽样、Core/SoftCore 按 `--heatmap-core-cap` 限量，避免大数据集图像过大 |
| `plots/private_genes_per_genome.<fmt>` | 每个基因组的 Private 基因数横向柱状图 |
| `plots/pca_scatter.<fmt>` | 基于基因存在/缺失矩阵的 PCA 散点图，每个基因组一个点并标注名称，坐标轴显示对应主成分的方差解释率 |
| `plots/mds_scatter.<fmt>` | 基于基因组间距离（`--mds-metric`）的 MDS/PCoA 散点图，每个基因组一个点并标注名称 |

`--plots` 参数可选择只生成部分图表（如 `--plots curve,pie`）或完全跳过（`--plots none`），跳过时仍会写出 `report.md`、`summary.json` 及 csv/tsv 文件。若输出目录已存在且非空，默认会报错并提示使用 `-f/--force` 覆盖。

## 七、使用示例

### 示例 1：基于 OrthoFinder 结果做泛基因组分析，全部使用默认参数

```bash
nwnet pan \
    -i orthofinder_wd/Results_Aug28 \
    -o ./pan_report
```

### 示例 2：显式提供基因组映射文件，并覆盖已存在的旧报告

```bash
nwnet pan \
    -i test_ecoli_GBR_bitscore/Orthogroups.txt \
    --genome-map genome_map.tsv \
    -o ./pan_report \
    -f
```

### 示例 3：调整分类阈值，仅生成稀释曲线与分类饼图，加大重复次数以获得更平滑的曲线

```bash
nwnet pan \
    -i test_ecoli_GBR_bitscore \
    --core-threshold 0.95 \
    --softcore-threshold 0.90 \
    --shell-threshold 0.10 \
    --curve-permutations 500 \
    --plots curve,pie \
    -o ./pan_report_custom
```

### 示例 4：基因组数量较多时限制热图规模，避免图像过大

```bash
nwnet pan \
    -i orthofinder_wd/Results_Aug28 \
    --heatmap-sample-frac 0.05 \
    --heatmap-core-cap 500 \
    -o ./pan_report_large
```

## 八、结果解读要点（经验总结）

```text
1. Heaps 定律 gamma 越接近 1，说明每新增一个基因组仍能贡献可观数量的新直系同源群
   （泛基因组高度开放，常见于生态位/基因组多样性较大的物种）；gamma 接近 0 则说明
   基因组库已趋于饱和（封闭）；
2. Core + SoftCore 占比可作为该基因组集合"核心保守性"的粗略度量，占比越高说明所
   分析的菌株/物种间亲缘关系越近、基因组结构越保守；
3. Private 基因数量排名靠前的基因组，通常对应发生了显著水平基因转移、生态位特化，
   或该基因组组装/注释质量存在异常（如污染、拼接碎片化导致大量单基因簇），建议结
   合基因组质量指标（如 BUSCO、N50）交叉核实；
4. 若某基因组的 Private OG 数量远高于同类基因组，也可能是基因组归属推断
   （`--genome-delimiter`/`--genome-map`）配置错误导致的假阳性，应优先排查。
```

## 九、相关代码位置

```text
nwnet/parameters.py   add_pan_arguments / pan_parameters_from_args / PanParameters
nwnet/cli.py           pan 子命令的执行入口
nwnet/pan/loader.py    文件解析、基因组归属推断/映射（PanGenomeData / load_pan_input）
nwnet/pan/stats.py     Core/SoftCore/Shell/Cloud 分类、基因组统计、大小分布（compute_pan_stats）
nwnet/pan/curve.py     稀释曲线计算、Heaps 定律拟合、Core 收缩饱和拟合与 bootstrap 置信区间估计
                       （compute_rarefaction_curve / fit_heaps_law / fit_core_genome_decay / bootstrap_saturation_estimate）
nwnet/pan/plot.py      各类图表绘制
nwnet/pan/report.py    终端摘要、Markdown 报告、JSON/CSV/TSV 导出（PanResult / run_pan_analysis / write_pan_reports）
tests/test_pan.py      对应单元测试
```
