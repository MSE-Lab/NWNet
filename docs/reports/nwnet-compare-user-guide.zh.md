# NWNet `compare` 子命令使用说明

本文档详细介绍 `nwnet compare` 子命令的功能、输入格式、参数、评价指标算法、输出内容及使用示例，帮助用户对不同直系同源群（Orthogroups）推断结果进行定量比较。

## 一、功能概述

`nwnet compare` 用于比较**两组聚类（Orthogroups）结果**之间的一致性与差异，典型使用场景包括：

```text
1. NWNet 结果 vs OrthoFinder（或其他工具）结果的一致性评估；
2. NWNet 同一数据集在不同参数（如 inflation、GBR_MAD 阈值）下的结果对比；
3. 任意两个聚类/分组结果（不局限于同源群）的划分一致性评估。
```

命令注册在 `nwnet/parameters.py`（参数定义 `add_compare_arguments`）与 `nwnet/cli.py`（执行逻辑），核心算法与报告生成位于 `nwnet/compare/` 包：

```text
nwnet/compare/loader.py    输入文件解析与格式自动识别
nwnet/compare/metrics.py   聚类相似度指标 + Jaccard 匹配 + Split/Merge 检测
nwnet/compare/report.py    终端摘要 / Markdown 报告 / JSON / TSV 导出
```

## 二、命令行用法

```bash
nwnet compare \
    -a path/to/nwnet_result \
    -b path/to/orthofinder_result \
    --name-a NWNet \
    --name-b OrthoFinder \
    -o ./comparison_report
```

### 参数说明

| 参数 | 简写 | 是否必需 | 默认值 | 说明 |
| :--- | :--- | :--- | :--- | :--- |
| `--input-a` | `-a` | 是 | - | 数据集 A 的路径（文件或目录，见下文格式说明） |
| `--input-b` | `-b` | 是 | - | 数据集 B 的路径 |
| `--output-dir` | `-o` | 否 | `None` | 详细报告输出目录；若省略，仅在终端打印摘要 |
| `--name-a` | - | 否 | `Dataset_A` | 数据集 A 的显示名称（用于终端与报告中） |
| `--name-b` | - | 否 | `Dataset_B` | 数据集 B 的显示名称 |
| `--format-a` | - | 否 | `auto` | 数据集 A 的文件格式，可选 `auto`/`txt`/`nwnet_txt`/`orthofinder_tsv`/`two_column_tsv` |
| `--format-b` | - | 否 | `auto` | 数据集 B 的文件格式，同上 |
| `--unassigned-mode` | - | 否 | `ignore` | 仅在一侧出现的基因如何处理，见下文 |
| `--min-split-genes` | - | 否 | `2` | 判定 Split/Merge 事件成员组分时的最小基因数阈值 |
| `--min-split-ratio` | - | 否 | `0.1` | 判定 Split/Merge 事件成员组分时的最小占比阈值 |
| `--force` | `-f` | 否 | `False` | 若输出目录已存在且非空，是否强制覆盖 |

## 三、支持的输入格式

`-a`/`-b` 既可以直接指定文件，也可以指定一个目录，程序会自动在目录下按以下优先级探测标准文件（`resolve_cluster_file`）：

```text
<dir>/Orthogroups/Orthogroups.txt
<dir>/Orthogroups/Orthogroups.tsv
<dir>/Orthogroups.txt
<dir>/Orthogroups.tsv
<dir>/clusters.tsv
<dir>/clusters.txt
```

> **注意**：若传入 OrthoFinder 的顶层工作目录（如 `orthofinder_wd`），其真正结果一般嵌套在 `Results_<日期>/Orthogroups/Orthogroups.tsv` 下，`resolve_cluster_file` 不会自动向下递归到 `Results_<日期>` 这一层，需要用户显式指定到 `Results_<日期>` 目录或更深层路径，例如：
> ```bash
> nwnet compare -a test_ecoli_GBR_bitscore -b orthofinder_wd/Results_Aug28 ...
> ```

当 `--format-a`/`--format-b` 为 `auto`（默认）时，`detect_file_format` 会读取文件前两行自动判断具体格式；也可以通过参数显式指定，跳过自动识别。支持以下三种具体格式：

### 1. NWNet / MCL 列表格式（`txt` / `nwnet_txt`）

每行一个簇，格式为 `簇ID: 基因1 基因2 基因3 ...`（以空格分隔基因）：

```text
OG0000000: geneA geneB geneC
OG0000001: geneD geneE
```

### 2. OrthoFinder 矩阵格式（`orthofinder_tsv`）

带表头的 TSV，第一列为簇 ID，其余每列对应一个基因组，单元格内基因用逗号分隔：

```text
Orthogroup	Genome1	Genome2
OG0000000	geneA, geneB	geneC
OG0000001	geneD	geneE
```

### 3. 通用两列映射格式（`two_column_tsv`）

最通用的 `gene_id <TAB> cluster_id` 两列格式（或反过来 `cluster_id <TAB> gene_id`，程序会通过统计两列的唯一值数量自动判断哪一列是基因、哪一列是簇：唯一值更多的一列被视为基因列）：

```text
geneA	OG0000000
geneB	OG0000000
geneC	OG0000001
```

若首行包含 `gene`/`protein`/`seq`/`id`/`cluster`/`og`/`group` 等关键词，会被识别为表头并跳过。

## 四、基因集合对齐处理（`--unassigned-mode`）

两个数据集覆盖的基因全集可能不完全一致（例如一方过滤了短序列或未分配基因）。`--unassigned-mode` 控制如何处理仅在一侧出现的基因：

| 取值 | 行为 |
| :--- | :--- |
| `ignore`（默认） | 仅在两数据集**基因交集**上计算划分一致性指标（ARI/AMI/NMI/...），仅出现在一侧的基因不参与该部分统计 |
| `singleton` | 取两数据集**基因并集**；仅出现在 A 中的基因在 B 侧被视为独立单元素簇（反之亦然），从而在指标计算中体现"未被对方覆盖"的惩罚 |

无论选择哪种模式，Jaccard 重叠分布、Split/Merge 事件检测始终基于各自数据集原始的簇成员（不受该参数影响）。

## 五、评价指标算法详解

核心指标计算位于 `nwnet/compare/metrics.py`，全部为纯 Python 实现（不依赖 scikit-learn），并已与 `scikit-learn` 对应函数做过数值对照验证（多组随机数据误差 < 1e-6）。

### 1. 划分一致性指标（Partition Agreement Metrics）

将数据集 A 的簇标签视为参照分类（reference classes），数据集 B 的簇标签视为待评估的聚类结果（predicted clusters）：

| 指标 | 含义 | 取值范围 |
| :--- | :--- | :--- |
| **ARI**（Adjusted Rand Index） | 基于基因对（pairwise）的重合度，并对随机聚类的期望值做了校正 | 约 [-1, 1]，1 为完全一致 |
| **AMI**（Adjusted Mutual Information） | 基于信息熵的互信息，同样对随机期望做了校正，对簇数量、簇大小分布不均衡更鲁棒 | 约 [-1, 1]，接近 0 表示与随机划分无异 |
| **NMI**（Normalized Mutual Information） | 互信息除以两个划分熵的（几何）均值归一化 | [0, 1] |
| **FMI**（Fowlkes-Mallows Index） | 基因对上的 Precision 与 Recall 的几何平均 | [0, 1] |
| **Homogeneity（同质性）** | 数据集 B 中的每个簇，其成员是否只来自数据集 A 的单一类别（以 A 为参照） | [0, 1] |
| **Completeness（完整性）** | 数据集 A 中每个类别的全部成员，是否都落在数据集 B 的同一个簇中 | [0, 1] |
| **V-Measure** | Homogeneity 与 Completeness 的调和平均 | [0, 1] |

> **解读技巧**：若 Completeness 明显高于 Homogeneity，通常说明数据集 A 中的多个簇在数据集 B 中被**合并（Merge）**成了同一个簇；反之若 Homogeneity 明显高于 Completeness，通常说明数据集 A 中的簇在数据集 B 中被**拆分（Split）**了。该结论可结合下文的 Split/Merge 事件明细进一步验证。

其中 AMI 依赖对期望互信息（Expected Mutual Information, EMI）的计算，采用了基于超几何分布的公式，并针对大规模同源群数据集（数万级别簇数量）做了效率优化，避免出现平方级枚举带来的性能瓶颈。

### 2. Jaccard 重叠分布与最佳匹配（`compute_og_matches` / `compute_jaccard_distribution`）

对数据集 A 中的每个簇，在数据集 B 中寻找与其**基因重叠数最多**的簇作为"最佳匹配"（best match），并计算：

```text
intersection_size  = |A_cluster ∩ B_cluster|
jaccard            = |A_cluster ∩ B_cluster| / |A_cluster ∪ B_cluster|
overlap_ratio      = |A_cluster ∩ B_cluster| / |A_cluster|
```

随后按 Jaccard 值将所有簇归入以下区间并统计数量、占比、均值/中位数：

| 区间 | 含义 |
| :--- | :--- |
| Exact Match（`Jaccard = 1.0`） | 两侧簇成员完全一致 |
| High Overlap（`0.9 <= Jaccard < 1.0`） | 高度相似，仅有极少数基因差异 |
| Moderate Overlap（`0.5 <= Jaccard < 0.9`） | 中度相似 |
| Low Overlap（`0 < Jaccard < 0.5`） | 低度相似 |
| No Overlap（`Jaccard = 0.0`） | 该簇在对侧没有任何共同基因（含无最佳匹配的情况） |

该分布会双向计算：`A -> B` 与 `B -> A` 各自独立统计（因为最佳匹配关系不一定对称）。

### 3. Split / Merge 事件检测（`detect_split_events` / `detect_merge_events`）

用于定位**具体哪些簇发生了分裂或合并**，而不仅仅是给出一个全局标量指标：

- **Split 事件**：数据集 A 中的一个簇，其成员在数据集 B 中被拆分到了多个簇中；
- **Merge 事件**：数据集 A 中的多个簇，其成员在数据集 B 中被合并进了同一个簇。

判定时会用 `--min-split-genes`（最少重叠基因数）与 `--min-split-ratio`（最少重叠占比）两个阈值过滤掉噪声级别的小碎片重叠（例如某簇仅因 1 个基因的归属差异就被误判为发生了分裂/合并）。只有当某个源簇被拆分成 **2 个以上**满足阈值的目标簇（或反之被 2 个以上源簇合并）时，才计为一次 Split/Merge 事件。

## 六、输出内容

### 1. 终端摘要（始终打印）

```text
==================== Orthogroup Comparison Summary ====================
Dataset A (NWNet): 149,437 genes across 8,545 clusters
Dataset B (OrthoFinder): 152,077 genes across 8,786 clusters
Common genes: 149,437 | Evaluated genes (ignore): 149,437

[Partition Agreement Metrics]
  Adjusted Rand Index (ARI):            0.9366
  Adjusted Mutual Information (AMI):    0.9771
  Normalized Mutual Information (NMI):  0.9913
  Fowlkes-Mallows Index (FMI):          0.9375
  Homogeneity (B clusters pure w.r.t. A):  0.9860
  Completeness (A classes captured by B):  0.9967
  V-Measure:                            0.9913
  (A = Dataset A treated as reference classes, B = Dataset B treated as clusters)

[Cluster Overlap Distribution (NWNet -> OrthoFinder)]
  Exact Matches (Jaccard = 1.0):        4,985 (58.3%)
  High Overlap (0.9 <= Jaccard < 1.0):  412 (4.8%)
  Moderate Overlap (0.5 <= Jaccard < 0.9): 1,384 (16.2%)
  Low Overlap (0 < Jaccard < 0.5):      1,764 (20.6%)
  Mean / Median Jaccard:                0.7830 / 1.0000

[Granularity / Topology Differences]
  Split Events (NWNet split in OrthoFinder):   126
  Merge Events (NWNet merged in OrthoFinder):  1,163
=======================================================================
```

### 2. 详细报告文件（当指定 `-o/--output-dir` 时生成）

| 文件 | 内容 |
| :--- | :--- |
| `report.md` | 完整 Markdown 报告：概览表、划分一致性指标表（含指标含义说明与 Merge/Split 关联提示）、A→B 与 B→A 双向 Jaccard 重叠分布表、Top 10 Split 事件明细、Top 10 Merge 事件明细 |
| `summary.json` | 结构化摘要（数据集基本信息、划分指标、双向 Jaccard 分布统计、Split/Merge 事件计数），便于脚本自动化解析 |
| `og_matches_a_to_b.tsv` | A 中每个簇在 B 中的最佳匹配明细：`og_id_A, size_A, best_match_og_B, size_B, intersection, jaccard, overlap_ratio` |
| `split_events.tsv` | 每一条 Split 事件的具体拆分去向：`source_og_A, source_size, target_og_B, gene_count, fraction` |
| `merge_events.tsv` | 每一条 Merge 事件的具体来源组成：`target_og_B, target_size, source_og_A, gene_count, fraction` |

若输出目录已存在且非空，默认会报错并提示使用 `-f/--force` 覆盖。

## 七、使用示例

### 示例 1：NWNet 结果与 OrthoFinder 结果对比，仅看终端摘要

```bash
nwnet compare \
    -a test_ecoli_GBR_bitscore \
    -b orthofinder_wd/Results_Aug28 \
    --name-a NWNet \
    --name-b OrthoFinder
```

### 示例 2：生成完整报告目录，并覆盖已存在的旧报告

```bash
nwnet compare \
    -a test_ecoli_GBR_bitscore \
    -b orthofinder_wd/Results_Aug28 \
    --name-a NWNet \
    --name-b OrthoFinder \
    -o ./comparison_report \
    -f
```

### 示例 3：比较两个通用两列格式的聚类结果（如 MMseqs2 / CD-HIT 输出），并将未共同覆盖的基因视为单元素簇

```bash
nwnet compare \
    -a run_params_A/clusters.tsv \
    -b run_params_B/clusters.tsv \
    --format-a two_column_tsv \
    --format-b two_column_tsv \
    --unassigned-mode singleton \
    -o ./param_ablation_report
```

## 八、结果解读要点（经验总结）

```text
1. ARI > 0.9 且 AMI > 0.95 通常表示两组划分在绝大多数核心簇上高度一致；
2. 中位数 Jaccard 接近 1.0 且 Exact Match 占比高，说明保守/单拷贝核心基因簇几乎完全对齐；
3. Merge Events 明显多于 Split Events（或反之），配合 Completeness 高于 Homogeneity（或反之）
   的模式，可用来判断某一侧的聚类是偏向"过度合并"还是"过度拆分"；
4. 低 Jaccard 重叠（<0.5）的簇多集中在小簇（2-3 个成员）时，属于统计上正常的边界波动，
   而非算法性缺陷，可在报告的 Split/Merge 事件明细中进一步核实。
```

## 九、相关代码位置

```text
nwnet/parameters.py   add_compare_arguments / compare_parameters_from_args / CompareParameters
nwnet/cli.py           compare 子命令的执行入口
nwnet/compare/loader.py   文件格式识别与解析（ClusterSet / load_cluster_set）
nwnet/compare/metrics.py  ARI/AMI/NMI/FMI/V-Measure 等指标实现，Jaccard 匹配，Split/Merge 检测
nwnet/compare/report.py   终端摘要、Markdown 报告、JSON/TSV 导出（ComparisonResult / run_comparison）
tests/test_compare.py     对应单元测试
```
