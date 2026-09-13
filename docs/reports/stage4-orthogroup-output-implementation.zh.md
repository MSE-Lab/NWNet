# 第四部分实现报告：Orthogroup 结果输出

## 当前调用方式

第四部分已经接入总流程：

```text
python -m nwnet run --input-dir <fasta_dir> --output-dir <output_dir>
```

如果 `<output_dir>/Orthogroups/` 已经存在并且里面已有结果文件，程序会在总流程开始时停止运行，提示用户使用新的输出目录或显式添加 `--force`。这样可以避免无意识复用或覆盖已经完成的最终结果。

内部连接关系：

```text
output/intermediates/mcl/<mcl_mode>/clusters.tsv
output/intermediates/mappings/genomes.tsv
output/intermediates/mappings/proteins.tsv
        |
        v
output/Orthogroups/
```

## 第四部分功能

第四部分完成以下工作：

1. 读取第三部分 MCL 的整数 ID 聚类结果。
2. 读取第一部分生成的 `genomes.tsv` 和 `proteins.tsv`。
3. 执行 **SoftCore 靶向代表序列挽救机制**（`--softcore-rescue`）：对覆盖度在 95%~99%、单拷贝比例 $\ge 90\%$ 的 SoftCore 候选簇，提取其代表序列探针，仅针对缺失基因组中的 Unassigned 孤立基因及微型碎片簇进行轻量比对与单射贪心召回。
4. 将 `protein_index` 转回完整 `protein_id`。
5. 按 cluster 大小从大到小生成稳定 OG 编号。
6. 输出 Orthogroups、Summary、Singlecopy、UnassignedGenes、GeneCount、SoftCore_Rescued.tsv 与 OutputStats.json。
7. 可选输出 benchmark pairwise TSV。

## 屏幕输出

第四部分运行时会打印关键进度信息，包括：

- 读取的 `genomes.tsv`、`proteins.tsv`、`clusters.tsv` 路径。
- 基因组数量、蛋白数量、MCL cluster 数量。
- 生成的 Orthogroup 数量。
- 未分配基因数量。
- 是否输出 benchmark pairwise TSV。
- benchmark pair 数量。
- 最终 `Orthogroups/` 输出目录。

## 输入文件

```text
output/intermediates/mcl/<mcl_mode>/clusters.tsv
output/intermediates/mappings/genomes.tsv
output/intermediates/mappings/proteins.tsv
```

内存优化：第四部分读取 `proteins.tsv` 时只保留结果输出实际需要的 `protein_index`、`protein_id`、`genome_index`。`genome_id` 和 `local_protein_id` 仍保留在映射文件中，但不会为每个蛋白常驻到第四部分的 Python 对象中。

`clusters.tsv` 字段：

```text
cluster_id	protein_index
```

## OG 编号与排序

OG 编号从：

```text
OG0000000
```

开始。

排序规则：

1. 先按 cluster 中基因数量从大到小排序。
2. 如果大小相同，按原始 `cluster_id` 从小到大排序。
3. 排序后依次编号。

每个 OG 内部基因排序：

1. 按 `genome_index` 从小到大。
2. 同一基因组内按 `protein_index` 从小到大。

## 输出文件

```text
output/Orthogroups/
  Orthogroups.txt
  Summary.txt
  Singlecopy.csv
  UnassignedGenes.txt
  Orthogroups.GeneCount.tsv
  SoftCore_Rescued.tsv
  OutputStats.json
  Benchmark/
    ortholog_pairs.tsv
```

### Orthogroups.txt

格式：

```text
OG0000000: geneA geneB geneC
```

基因使用完整 `protein_id`，例如：

```text
GCA_002494365.2|ORF_00008
```

### Summary.txt

字段：

```text
Type	Coverage	OrthogroupCount
```

分类规则：

```text
Core      >=99%
SoftCore  >=95% and <99%
Shell     >=15% and <95%
Cloud     <15%
```

每类后面输出满足该比例的 OG 数量。

### Singlecopy.csv

若某 OG 在每个基因组中恰好 1 个基因，则输出到 `Singlecopy.csv`。

格式：

```text
Orthogroup,genomeA,genomeB,genomeC
OG0000000,geneA,geneB,geneC
```

### UnassignedGenes.txt

未分配基因定义：

```text
存在于 proteins.tsv，但没有出现在任何多成员 MCL cluster 中的 protein
```

这包括两类情况：

- 没有出现在 `clusters.tsv` 中的 protein。
- 出现在 `clusters.tsv` 中，但所在 cluster 只有 1 个成员的 protein。

每行一个完整 `protein_id`。

未分配基因不加入 `Orthogroups.txt`，也不参与 Summary、Singlecopy 和 GeneCount 统计。该行为与 OrthoFinder 的 `Orthogroups_UnassignedGenes.tsv` 思路一致：主 Orthogroups 只保留多基因簇，单基因簇单独报告。

### Orthogroups.GeneCount.tsv

格式：

```text
Orthogroup	genomeA	genomeB	Total
OG0000000	1	2	3
```

### SoftCore_Rescued.tsv

当启用 `--softcore-rescue` 时输出该文件，记录所有被靶向召回并合并入高置信 Core 候选簇的蛋白序列明细。

字段：

```text
cluster_id	protein_index	protein_id	genome_index	genome_id	representative_protein_index	representative_protein_id	bitscore	identity	coverage	evalue
```

说明：
- `cluster_id`：目标聚类簇 ID。
- `protein_id` / `genome_id`：被成功挽救的蛋白及其所属基因组。
- `representative_protein_id`：用于识别比对的同源代表探针。
- `bitscore` / `identity` / `coverage` / `evalue`：局部高精度比对的具体质量指标。

### Benchmark pairwise TSV

默认不输出。

如果设置：

```text
--benchmark-export pairwise
```

则输出：

```text
output/Orthogroups/Benchmark/ortholog_pairs.tsv
```

格式为两列 tab 分隔、无表头：

```text
proteinA	proteinB
```

规则：

- 只输出同一 OG 内来自不同基因组的 protein pair。
- 不输出同基因组内部 pair。
- 不输出未分配基因。
- 去除 A-B / B-A 重复。
- 按两列字典序排序。

## 文件结构

四个部分的总文件结构单独保存在：

```text
docs/reports/project-file-structure.zh.md
```

本节只列出第四部分需要关注的局部结构：

```text
nwnet/
  parameters.py          全流程统一参数定义
  pipeline.py            总流程调度，第四部分由这里调用

  orthogroups/
    __init__.py
    pipeline.py          第四部分主流程
    loader.py            genomes/proteins/clusters 读取
    summary.py           OG 构建、分类、single-copy 判断
    rescue.py            SoftCore 靶向代表序列挽救机制
    writer.py            各结果文件写出
    benchmark.py         pairwise benchmark 导出
```

## 当前参数

第四部分参数来自统一参数文件：

```text
nwnet/parameters.py
```

相关参数：

```text
--benchmark-export none
--benchmark-export pairwise
```

## 测试结果

已运行：

```text
python -m unittest discover -s tests -v
```

结果：

```text
Ran 48 tests
OK
```

第四部分新增测试覆盖：

- OG 按大小从大到小排序并编号。
- OG 内基因按 genome/protein 顺序输出。
- Summary 分类统计。
- Singlecopy.csv 输出。
- UnassignedGenes.txt 输出，并确认单成员 cluster 不进入主 Orthogroups。
- Orthogroups.GeneCount.tsv 输出。
- benchmark pairwise TSV 输出，且排除同基因组 pair。
- 第四部分 `proteins.tsv` 读取只保留 orthogroup 输出需要的轻量字段。
