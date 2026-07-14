# 网络优化设计

## 范围

本文档描述 NWNet 的第二阶段：对第一阶段生成的初始蛋白相似性网络进行网络优化，输出后续 MCL 使用的最终加权无向网络。

本阶段输入第一阶段的 `initial_protein_network.tsv`，输出只包含整数蛋白 ID 和最终权重的 `optimized_network.tsv`。

## 目标

- 基于初始蛋白相似性网络构建基础无向网络。
- 支持四种基础网络处理方法：`rbh`、`cutoff`、`global-best-hit`、`orthofinder`。
- 对基础网络划分连通分量，并为足够大的连通分量挑选代表序列。
- 通过代表序列跨连通分量比对补充连接。
- 基于代表补边形成 CC meta-graph，并只对代表序列直接支持的 CC pair 进行跨原始 CC 的 all-to-all 补边。
- 使用 Jaccard 对最终网络边权进行结构修饰。
- 输出简洁的三列 MCL 输入网络。

## 输入

主要输入：

```text
output/initial_network/initial_protein_network.tsv
```

输入字段来自第一阶段：

```text
source_protein_index	target_protein_index	weight	identity	coverage	evalue	bitscore
0	892	0.432	43.2	0.71	1e-20	88.5
```

辅助输入：

```text
output/mappings/proteins.tsv
output/mappings/protein_sequences.faa
```

`proteins.tsv` 用于从 `protein_index` 还原完整 `protein_id` 和所属 genome。代表序列和 CC FASTA 的氨基酸序列从第一阶段生成的 `protein_sequences.faa` 中提取。

## 输出

最终优化网络：

```text
output/network_optimization/optimized_network.tsv
```

字段：

```text
source_protein_index	target_protein_index	final_weight
0	892	0.623
```

该文件只输出三列，不额外输出边来源或详细审计字段。

建议输出目录结构：

```text
output/network_optimization/
  optimized_network.tsv
  representatives.faa
  representatives.tsv
  representative_hits.tsv
  representative_alignment/
  cc_pair_alignments/
    cc_12__cc_45/
      hits.tsv
      status.json
  cc_fastas/
    cc_12.faa
  cc_databases/
    diamond/
      cc_45.dmnd
  metrics/
    network_optimization_metrics.json
    connected_components.tsv
    meta_components.tsv
```

## 总体流程

```text
initial_protein_network.tsv
 -> 合并重复无向边
 -> 基础网络处理: rbh / cutoff / global-best-hit / orthofinder
 -> 基础无向网络
 -> 划分基础 connected components
 -> 跳过过小 CC
 -> 按 weighted degree 分层挑选代表序列
 -> 代表序列跨 CC 比对并补边
 -> 构建 CC meta-graph
 -> 划分 meta-components
 -> 跳过最大的若干 meta-components 和过大 meta-components
 -> 只对代表序列直接连接支持的 CC pair 做 all-to-all
 -> 通过阈值的跨 CC hits 补入网络
 -> Jaccard 权重优化
 -> optimized_network.tsv
```

## 重复边合并

读入初始网络时，将边视为无向边。

规则：

- `A-B` 和 `B-A` 视为同一条无向边。
- 如果同一无向蛋白对出现多条记录，保留 `weight` 最大的一条。
- 保留最大 `weight` 记录对应的 `identity`、`coverage`、`evalue` 和 `bitscore`。
- 如果 `weight` 完全相同，保留首次读到的记录，保证实现简单且可复现。

## 基础网络处理方法

通过参数选择基础网络处理方法：

```text
--network-method rbh
--network-method cutoff
--network-method global-best-hit
--network-method orthofinder
```

默认方法：

```text
network_method = rbh
```

四种方法都围绕 `weight` 工作。第一阶段默认 `weight = identity / 100`，因此默认情况下 `weight` 等价于 identity 的归一化值。如果第一阶段使用其他边权策略，第二阶段仍统一使用 `weight`。

### RBH

RBH 是默认基础网络处理方法。

规则：

- 按 `weight` 判断 best hit。
- best hit 范围是每个蛋白对每个目标基因组分别选择。
- 如果同一个蛋白在某个目标基因组中存在多个并列最高 `weight` 的 hit，则全部保留为 best hits。
- 如果蛋白 `u` 的 best hit 集合包含 `v`，且蛋白 `v` 的 best hit 集合包含 `u`，则保留 `u-v` 为 RBH 边。
- RBH 输出为无向网络。

该规则允许一对多或多对多 RBH 边，适合保留潜在旁系同源关系。

### Cutoff

Cutoff 方法只使用一个阈值：

```text
min_weight = 0.2
```

规则：

- 保留所有 `weight >= min_weight` 的边。
- 输出为无向网络。

`min_weight` 允许用户调节。

### Global Best Hit

Global best hit 方法从 RBH 边自动确定全局阈值。

规则：

1. 先按 RBH 方法得到所有 RBH 边。
2. 在 RBH 边中找到最低 `weight`。
3. 将该最低值作为 `global_threshold`。
4. 在初始网络中保留所有 `weight >= global_threshold` 的边。
5. 输出为无向网络。

### OrthoFinder-like

OrthoFinder-like 方法模仿 OrthoFinder 的 `ConnectAllBetterThanAnOrtholog` 思路，用 RBH 推断每个 query 蛋白自己的动态阈值。

规则：

1. 按每个蛋白到每个目标基因组的 best hit 判断真实双向 RBH。
2. 对每个 query 蛋白，在其所有 RBH hit 中取最低 `weight` 作为 `query_threshold`。
3. 保留该 query 蛋白所有 `weight >= query_threshold` 的有向边。
4. 如果 query 蛋白没有任何 RBH，则使用其最佳非自身 hit 加一个极小值作为阈值，避免仅凭单向 best hit 连边。
5. 最后输出为无向网络，重复边保留最大权重。

该方法与 `global-best-hit` 的区别是阈值粒度：`global-best-hit` 只有一个全局阈值，而 `orthofinder` 为每个 query 蛋白单独估计阈值。当前实现复用 NWNet 第一阶段的 `weight` 字段；使用 `--weighting bitscore` 时会比默认 identity 更接近 OrthoFinder 的权重来源，但尚未包含 OrthoFinder 的长度归一化步骤。

## 基础 CC 划分

对基础无向网络划分 connected components，简称 CC。

每个 CC 记录：

```text
cc_id
protein_count
edge_count
```

建议输出：

```text
output/network_optimization/metrics/connected_components.tsv
```

小 CC 过滤规则：

```text
min_cc_size_for_representatives = 5
```

- `CC size < 5` 的 CC 不挑选代表序列。
- 这些小 CC 不参与代表序列比对。
- 这些小 CC 仍保留在基础网络和最终网络中。
- 该阈值允许用户调节。

## 代表序列选择

只对 `CC size >= min_cc_size_for_representatives` 的 CC 挑选代表序列。

代表数量：

```text
num_representatives = ceil(sqrt(CC_size))
min_representatives = 1
max_representatives = 5
```

实际代表数量限制在 `[1, 5]` 内，且不超过 CC 内节点数量。

排序指标：

```text
weighted_degree(node) = sum(weight of adjacent edges)
```

挑选规则：

1. 对 CC 内每个节点计算 `weighted_degree`。
2. 按 `weighted_degree` 从高到低排序。
3. 将排序后的节点分成 `num_representatives` 个层。
4. 每层选择 `weighted_degree` 最高的一个节点作为代表。
5. 如果某层为空，则跳过。
6. 如果代表数量不足，从剩余节点中按 `weighted_degree` 从高到低补足。
7. 如果 `weighted_degree` 并列，优先选择 `protein_index` 更小的节点，保证可复现。

代表序列输出：

```text
output/network_optimization/representatives.faa
output/network_optimization/representatives.tsv
```

`representatives.faa` header 格式：

```text
>protein_index|protein_id
```

示例：

```text
>123|GCA_002494365.2|ORF_00008
MPVSCYLCIFLNVGLGEGSALPV...
```

`representatives.tsv` 建议字段：

```text
cc_id	protein_index	protein_id	genome_index	weighted_degree	layer
0	123	GCA_002494365.2|ORF_00008	4	12.83	0
```

## 代表序列比对与补边

代表序列之间只比较来自不同 CC 的蛋白。

同一个 CC 内的代表序列不再互相比对。

比对后端沿用第一阶段：

- 默认 `diamond`
- 可选 `blastp`
- 可选 `mmseqs2`

阈值沿用第一阶段默认值：

```text
identity >= 20%
coverage >= 50%
evalue <= 1e-5
```

边权沿用第一阶段策略，默认：

```text
weight = identity / 100
```

补边规则：

- 如果两个来自不同 CC 的代表蛋白通过阈值，则直接在这两个代表蛋白之间加边。
- 新增边仍然是蛋白-蛋白边，不是抽象 CC-CC 边。
- 如果两个 CC 之间多个代表蛋白对都通过阈值，则全部加入网络。

代表序列比对结果：

```text
output/network_optimization/representative_hits.tsv
```

建议字段：

```text
source_protein_index	target_protein_index	weight	identity	coverage	evalue	bitscore
123	901	0.381	38.1	0.64	1e-12	77.0
```

代表序列比对不做断点续接，每次运行重新计算。

## CC Meta-Graph

代表序列补边之后，构建 CC meta-graph。

定义：

- meta-node：基础网络中的原始 CC。
- meta-edge：代表序列补边连接了两个原始 CC。

然后在 meta-graph 上划分 meta-components。

每个 meta-component 表示一组可能应该进一步补充连接的原始 CC。

建议输出：

```text
output/network_optimization/metrics/meta_components.tsv
```

建议字段：

```text
meta_component_id	cc_count	protein_count	representative_edge_count	skipped	skip_reason
0	128	54231	366	true	skip_largest_rank
1	6	734	11	false	none
```

## Meta-Component 筛选

不是所有 meta-component 都进行内部跨 CC all-to-all。

默认跳过最大的若干 meta-components：

```text
skip_largest_meta_components = 3
```

排序依据：

```text
meta_component protein_count
```

即按 meta-component 覆盖的总蛋白数从大到小排序，默认跳过前三个。

同时设置硬上限：

```text
max_meta_component_protein_count = 5000
```

一个 meta-component 只有同时满足以下条件，才进入跨原始 CC all-to-all：

- 至少包含 2 个原始 CC。
- 不是按 protein count 排名前 `skip_largest_meta_components` 的大型 meta-component。
- `protein_count <= max_meta_component_protein_count`。

被跳过的 meta-component 仍保留代表序列补边，只是不做内部跨 CC all-to-all。

`skip_largest_meta_components` 和 `max_meta_component_protein_count` 都允许用户调节。

## 跨原始 CC All-to-All 补边

对未跳过的 meta-component，不再把其中所有原始 CC 两两展开。当前实现只比较代表序列补边已经直接支持的 CC pair。

不比较同一个原始 CC 内部的蛋白，因为原始 CC 内部在基础网络中已经连通。

示例：

```text
代表序列补边支持：CC1-CC2、CC2-CC3
```

需要比较：

```text
CC1 vs CC2
CC2 vs CC3
```

不需要比较：

```text
CC1 内部
CC2 内部
CC3 内部
CC1 vs CC3
```

跨 CC all-to-all 比对后，保留通过阈值的蛋白-蛋白 hit，并补入网络。

这样可以避免 meta-component 内 clique 式展开，显著减少 CC-pair job 数量。

阈值：

```text
identity >= 20%
coverage >= 50%
evalue <= 1e-5
```

边权默认：

```text
weight = identity / 100
```

## 跨 CC All-to-All 断点续接

跨原始 CC 的 all-to-all 可能计算量较大，因此需要断点续接。

每个待比较的原始 CC pair 是一个 job。

目录结构：

```text
output/network_optimization/cc_pair_alignments/
  cc_12__cc_45/
    hits.tsv
    status.json
```

安全写入流程：

1. 先写入 `hits.tmp.tsv`。
2. 任务成功后，将 `hits.tmp.tsv` 原子替换或重命名为 `hits.tsv`。
3. 最后写入 `status.json`，并将 `status` 标记为 `done`。

任务完成标准：

- `status.json` 存在
- `status.json.status == "done"`
- `hits.tsv` 存在

支持：

- `--force` 强制重跑已完成任务。
- 只跳过满足完成标准的任务。

## CPU 调度与缓存

跨 CC all-to-all 的每个 job 是蛋白集合之间的 pairwise 搜索。当前实现固定每个 CC-pair job 使用 1 个 CPU，并通过增加并行 job 数利用总 CPU。

用户只输入总 CPU 数：

```text
--cpus 100
```

调度规则：

```text
threads_per_job = 1
parallel_jobs = min(--cpus, pending_job_count)
```

为减少重复 IO 和建库开销，当前实现会缓存参与补边的 CC FASTA 和 DIAMOND 数据库：

```text
output/network_optimization/cc_fastas/
output/network_optimization/cc_databases/diamond/
```

- 每个参与补边的 CC 只提取并写出一次 FASTA。
- 使用 DIAMOND 时，每个作为 subject 的 CC 只建一次数据库，并被多个 CC-pair job 复用；如果 FASTA 更新或 DIAMOND 报告数据库损坏，程序会删除旧库并自动重建。

## Jaccard 权重优化

代表序列补边和跨 CC all-to-all 补边完成后，对最终网络进行 Jaccard 权重优化。

对每条边 `u-v`，计算：

```text
jaccard(u, v) = |N(u) ∩ N(v)| / |N(u) ∪ N(v)|
```

其中：

- `N(u)` 是 `u` 的所有邻居。
- `N(v)` 是 `v` 的所有邻居。
- 分子是共同邻居数量。
- 分母是邻居并集数量。

最终权重：

```text
final_weight = base_weight * (1 + jaccard(u, v))
```

不进行归一化。`final_weight` 可以大于 1。

## 网络指标

建议输出：

```text
output/network_optimization/metrics/network_optimization_metrics.json
```

建议记录：

- 输入边数
- 重复边合并后边数
- 基础网络方法
- 基础网络边数
- 基础 CC 数量
- 跳过的小 CC 数量
- 代表序列数量
- 代表序列补边数量
- meta-component 数量
- 被跳过的 meta-component 数量和原因
- 跨 CC all-to-all job 数量
- 跨 CC all-to-all 新增边数量
- Jaccard 优化前后权重范围
- 最终网络节点数
- 最终网络边数

## 校验与错误处理

实现时应校验：

- 输入网络文件存在。
- 输入网络包含必要字段。
- `protein_index` 可以在映射表中找到。
- `network_method` 是允许值之一。
- `min_weight` 在合理范围内。
- `min_cc_size_for_representatives >= 1`。
- `max_representatives >= min_representatives`。
- `skip_largest_meta_components >= 0`。
- `max_meta_component_protein_count >= 1`。
- 代表序列可以从原始 FASTA 或序列索引中提取。
- 选择的比对后端可用，或给出清晰错误信息。
- 跨 CC all-to-all 已完成任务同时具备 `status.json` 和 `hits.tsv`。

需要打印提醒的情况：

- 基础网络没有边。
- 没有符合大小阈值的 CC 可挑选代表序列。
- 代表序列比对没有产生补边。
- 所有 meta-components 都被跳过，未执行跨 CC all-to-all。
- Jaccard 分母为空时，将该边 Jaccard 视为 0。
