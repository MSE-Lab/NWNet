# 结果输出设计

## 范围

本文档描述 NWNet 的第四阶段：将第三阶段 MCL 聚类中间结果整理为用户可读的 orthogroup 输出文件。

本阶段不修改聚类结果，只负责：

- 将整数 `protein_index` 还原为完整 `protein_id`。
- 给聚类结果分配稳定的 OG 编号。
- 输出 `Orthogroups/` 文件夹。
- 生成 orthogroup 汇总、单拷贝列表、未分配基因列表和基因分布矩阵。
- 可选导出 benchmark 使用的 pairwise ortholog 文件。

总流程开始时会检查 `<output_dir>/Orthogroups/`。如果该目录已经存在且包含结果文件，并且用户没有添加 `--force`，程序会停止运行并提醒用户使用新的输出目录或显式添加 `--force`。

## 输入

主要输入来自第三阶段：

```text
output/mcl/global/clusters.tsv
```

或：

```text
output/mcl/adaptive/clusters.tsv
```

字段：

```text
cluster_id	protein_index
0	123
0	892
1	456
```

辅助输入来自第一阶段：

```text
output/mappings/genomes.tsv
output/mappings/proteins.tsv
```

`genomes.tsv`：

```text
genome_index	genome_id	fasta_path
0	GCA_002494365.2	input/GCA_002494365.2.faa
```

`proteins.tsv`：

```text
protein_index	protein_id	genome_index	genome_id	local_protein_id
0	GCA_002494365.2|ORF_00008	0	GCA_002494365.2	ORF_00008
```

## 输出目录

第四阶段输出目录：

```text
Orthogroups/
  Orthogroups.txt
  Summary.txt
  Singlecopy.csv
  UnassignedGenes.txt
  Orthogroups.GeneCount.tsv
  OutputStats.json
  Benchmark/
    ortholog_pairs.tsv
```

`Benchmark/` 目录为可选输出，仅当用户显式启用 benchmark export 时生成。

## OG 构建规则

MCL 的每个 cluster 对应一个 OG。

OG 编号默认从：

```text
OG0000000
```

开始。

编号和输出排序：

1. 先按 OG 总基因数从大到小排序。
2. 如果总基因数相同，按原始 `cluster_id` 从小到大排序。
3. 排序后依次编号为 `OG0000000`、`OG0000001`、`OG0000002`。

每个 OG 内部基因排序：

1. 按 `genome_index` 从小到大排序。
2. 同一基因组内按 `protein_index` 从小到大排序。

所有用户可读输出中的基因名使用完整 `protein_id`，例如：

```text
GCA_002494365.2|ORF_00008
```

## Orthogroups.txt

文件：

```text
Orthogroups/Orthogroups.txt
```

格式：

```text
OG0000000: geneA geneB geneC
OG0000001: geneD geneE
```

示例：

```text
OG0000000: GCA_002494365.2|ORF_00008 GCA_002951695.1|ORF_00120
```

规则：

- 每行一个 OG。
- 冒号前是 OG ID。
- 冒号后是该 OG 的完整 `protein_id` 列表。
- OG 行按 OG 编号排序。
- 基因列表按 `genome_index`、`protein_index` 排序。

## Summary.txt

文件：

```text
Orthogroups/Summary.txt
```

统计每类 orthogroup 的数量。

覆盖比例定义：

```text
presence_ratio = 有该 OG 成员的基因组数量 / 总基因组数量
```

分类规则：

```text
Core      >= 99%
SoftCore  >= 95% 且 < 99%
Shell     >= 15% 且 < 95%
Cloud     < 15%
```

输出格式：

```text
Type	Coverage	OrthogroupCount
Core	>=99%	120
SoftCore	>=95% and <99%	35
Shell	>=15% and <95%	482
Cloud	<15%	901
```

规则：

- 只统计 `Orthogroups.txt` 中的 OG。
- 未分配基因不参与 Summary 统计。

## Singlecopy.csv

文件：

```text
Orthogroups/Singlecopy.csv
```

如果某个 OG 在每个基因组中恰好 1 个基因，则列入单拷贝列表。

格式：

```text
Orthogroup,GCA_000599645.1,GCA_000662395.1,GCA_000978845.2
OG0000123,GCA_000599645.1|ORF_00001,GCA_000662395.1|ORF_00123,GCA_000978845.2|ORF_00456
```

规则：

- 第一列为 `Orthogroup`。
- 后续列为所有 `genome_id`。
- genome 列顺序沿用 `genomes.tsv` 中的 `genome_index` 顺序。
- 每个单元格填写该 genome 在该 OG 中唯一的完整 `protein_id`。
- 只有覆盖全部基因组且每个基因组恰好 1 个基因的 OG 才输出。
- 未分配基因不参与 Singlecopy 统计。

## UnassignedGenes.txt

文件：

```text
Orthogroups/UnassignedGenes.txt
```

未分配基因定义：

```text
存在于 proteins.tsv 中，但没有出现在任何 MCL cluster 中的 protein
```

格式：

```text
GCA_002494365.2|ORF_00008
GCA_002494365.2|ORF_00019
```

规则：

- 每行一个完整 `protein_id`。
- 按 `genome_index`、`protein_index` 排序。
- 未分配基因不单独成正式 OG。
- 未分配基因不参与 `Orthogroups.txt`、`Summary.txt`、`Singlecopy.csv` 或 `Orthogroups.GeneCount.tsv`。

## Orthogroups.GeneCount.tsv

文件：

```text
Orthogroups/Orthogroups.GeneCount.tsv
```

统计每个 OG 在每个基因组中的基因数量。

格式：

```text
Orthogroup	GCA_000599645.1	GCA_000662395.1	GCA_000978845.2	Total
OG0000000	38	2	1	41
OG0000001	1	20	26	47
```

规则：

- 第一列为 `Orthogroup`。
- 中间列为所有 `genome_id`。
- genome 列顺序沿用 `genomes.tsv` 中的 `genome_index` 顺序。
- `Total` 为该 OG 的总基因数。
- OG 行按 OG 编号排序；由于 OG 编号已按总基因数从大到小分配，因此该文件默认从最大 OG 到最小 OG 排列。
- 未分配基因不参与 GeneCount 统计。

## 可选 Benchmark Export

Benchmark export 默认不生成，只有用户显式设置参数时才输出。

参数取值：

```text
--benchmark-export none
--benchmark-export pairwise
```

选择 pairwise 时输出：

```text
--benchmark-export pairwise
```

输出文件：

```text
Orthogroups/Benchmark/ortholog_pairs.tsv
```

格式为两列 tab 分隔，无表头：

```text
P01308	P30410
P01308	P01325
P01308	P01326
P01308	P01322
P01308	P01323
P30410	P01325
```

导出规则：

- 从 `Orthogroups.txt` 中的每个 OG 生成 pairwise protein pairs。
- 只输出来自不同 `genome_id` 的 protein pair。
- 不输出同一 `genome_id` 内部 protein pair。
- 每个 pair 按 `protein_id` 字符串排序，避免 `A-B` 和 `B-A` 重复。
- 整个文件按第一列、第二列字典序排序。
- 无表头。
- 未分配基因不参与 benchmark export。

说明：

- Orthology Benchmarking Service 当前按 protein pairs 评估，接受两列 tab 分隔的 orthologous protein IDs。
- OrthoXML v0.3 也被支持，但需要更复杂的 ortholog/paralog 结构表达。第一版结果输出模块优先支持 pairwise TSV。

## 统计指标

当前实现额外输出：

```text
Orthogroups/OutputStats.json
```

记录内容：

- 总基因组数
- 总 protein 数
- MCL cluster 数
- 输出 OG 数
- 未分配基因数
- Core OG 数
- SoftCore OG 数
- Shell OG 数
- Cloud OG 数
- Singlecopy OG 数
- 是否生成 benchmark export
- benchmark pair 数量

## 校验与错误处理

实现时应校验：

- `clusters.tsv` 存在。
- `genomes.tsv` 存在。
- `proteins.tsv` 存在。
- 每个 `protein_index` 能在 `proteins.tsv` 中找到。
- 每个 `genome_index` 能在 `genomes.tsv` 中找到。
- 同一个 `protein_index` 不应出现在多个 cluster 中；若出现，应报错。
- `protein_id` 全局唯一。
- `genome_id` 顺序可由 `genomes.tsv` 稳定确定。

需要打印提醒的情况：

- 存在未分配基因。
- 没有任何 single-copy OG。
- 没有生成 benchmark export。
- benchmark export 中没有 pair。
