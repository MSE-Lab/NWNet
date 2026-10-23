# NWNet 完整说明文档

本文档汇总 NWNet 当前完整流程、模块功能、输入输出文件、关键参数和运行注意事项。NWNet 的目标是：输入按基因组组织的蛋白 FASTA 文件，输出 orthogroup 同源簇结果。

## 一、总体目标

NWNet 是一个基于小世界网络采样和网络聚类的同源推断流程。

输入：

```text
一个目录，目录中每个 FASTA 文件代表一个基因组；
每个 FASTA 文件中包含该基因组的多个蛋白序列。
```

输出：

```text
Orthogroups/Orthogroups.txt
Orthogroups/Summary.txt
Orthogroups/Singlecopy.csv
Orthogroups/UnassignedGenes.txt
Orthogroups/Orthogroups.GeneCount.tsv
可选：Orthogroups/Benchmark/ortholog_pairs.tsv
```

总体流程：

```text
protein FASTA files
  -> Stage 1 初始相似性网络构建
  -> Stage 2 网络优化
  -> Stage 3 MCL / Adaptive MCL 聚类
  -> Stage 4 Orthogroup 结果输出
```

## 二、安装与依赖

Python 版本：

```text
Python >= 3.10
```

Python 依赖：

```text
igraph>=0.11
numpy>=1.24
matplotlib>=3.7
```

外部工具：

```text
DIAMOND    默认比对工具
BLASTP     可选比对工具
MMseqs2    可选比对工具
MCL        聚类工具，global 和 adaptive 模式都会在流程开始时检查
```

安装方式：

```bash
cd /path/to/NWNet
pip install -e .
```

安装后命令行入口：

```bash
nwnet run --help
nwnet compare --help
nwnet pan --help
```

NWNet 命令行采用子命令组织：

```text
nwnet run       完整流程：输入蛋白 FASTA，输出 orthogroup 同源簇结果
nwnet compare   比较两组聚类（Orthogroups）结果之间的一致性与差异
nwnet pan       对单个聚类结果做泛基因组结构分析（Core/SoftCore/Shell/Cloud、累积曲线、可视化）
nwnet phylo     基于单拷贝核心基因构建简单的 supermatrix 物种树（mafft + trimAl + FastTree）
```

## 三、基本运行命令

最常用运行方式：

```bash
nwnet run \
  --input-dir /path/to/faa \
  --output-dir /path/to/result \
  --threads 32
```

使用 GBR 网络方法和全局 MCL 的测试命令：

```bash
nwnet run \
  --input-dir /path/to/faa \
  --output-dir /path/to/result_gbr_global \
  --threads 32 \
  --network-method GBR \
  --mcl-mode global \
  --inflation 1.2
```

如果输出目录中已经存在最终结果：

```text
<output_dir>/Orthogroups/
```

并且该目录内已有结果文件，程序会在流程开始时停止运行，提示用户换用新的输出目录或显式添加：

```bash
--force
```

这样可以避免无意识复用或覆盖已经完成的最终结果。

## 四、输入 FASTA 规则

### 4.1 基因组组织方式

输入目录下每个 FASTA 文件代表一个基因组。

示例：

```text
faa/
  GCA_002494365.2.faa
  GCA_002741275.1.faa
  GCA_002945135.3.faa
```

### 4.2 普通 genome_id|gene_id 格式

如果 FASTA header 使用：

```text
>GCA_002494365.2|ORF_00008 unannotated protein
```

则 protein_id 保留为：

```text
GCA_002494365.2|ORF_00008
```

也就是同时保留基因组名和蛋白名，避免不同基因组中 `ORF_00008` 重复。

### 4.3 UniProt 格式

如果 FASTA header 使用：

```text
>sp|P14835|PSBH_SYNY3 Photosystem II reaction center protein H
```

程序会识别 UniProt 风格 ID，并使用 accession：

```text
P14835
```

此时 genome_id 来自文件名去掉后缀，例如：

```text
UP000000425_122586.fasta -> UP000000425_122586
```

该规则是适应性的：普通 `genome_id|gene_id` 格式保留完整 ID，UniProt 格式输出 accession。

## 五、总目录结构

默认完整运行成功后，程序会保留中间过程目录，方便检查、复用和断点续接。所有过程文件统一放在 `intermediates/` 下；最终结果仍直接放在 `Orthogroups/` 下：

```text
output/
  nwnet.log
  intermediates/
    mappings/
      genomes.tsv
      proteins.tsv
      protein_sequences.faa
      genome_fastas/

    genome_network/
      genome_edges.tsv
      genome_network_metrics.json

    alignments/
      databases/
      0__1/
        raw_hits.tsv
        hits.tsv
        status.json

    manifests/
      comparison_jobs.tsv

    initial_network/
      initial_protein_network.tsv

    network_optimization/
      base_network.tsv
      optimized_network.tsv
      representatives.tsv
      representatives.faa
      representative_hits.tsv
      representative_alignment/
      cc_pair_alignments/
      cc_fastas/
      cc_databases/
      _stage_runner/
      metrics/
        connected_components.tsv
        meta_components.tsv
        network_optimization_metrics.json

    mcl/
      global/
        input_network.tsv
        clusters.tsv
        mcl_params.json
      adaptive/
        clusters.tsv
        mcl_params.json
      adaptive_cc_edges/
      adaptive_jobs/
      _stage_runner/
      metrics/
        adaptive_cc_metrics.tsv
        mcl_metrics.json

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

如果运行时增加：

```bash
--clean-intermediates
```

则流程成功后会删除 `intermediates/`，只保留 `Orthogroups/` 和 `nwnet.log`：

```text
output/
  nwnet.log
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

## 六、Stage 0：总流程与预检查

相关文件：

```text
nwnet/cli.py
nwnet/pipeline.py
nwnet/preflight.py
nwnet/parameters.py
```

功能：

1. 解析命令行参数。
2. 配置 `nwnet.log`。
3. 检查最终结果目录是否已经存在。
4. 检查本次运行需要的外部工具。
5. 顺序执行四个阶段。
6. Stage 2 网络优化和 Stage 3 MCL 默认由内部子进程执行；子进程结束后，操作系统会回收该阶段 Python 堆内存，父进程只读取很小的 summary JSON。
7. 输出每个阶段耗时和总耗时。

预检查内容：

```text
--align-method diamond  -> 检查 diamond
--align-method blastp   -> 检查 blastp 和 makeblastdb
--align-method mmseqs2  -> 检查 mmseqs
任意 mcl 模式             -> 检查 mcl
adaptive MCL 大 CC 分析   -> 需要 Python igraph
```

屏幕输出会同步写入：

```text
output/nwnet.log
```

## 七、Stage 1：初始相似性网络构建

相关目录：

```text
nwnet/initial_network/
nwnet/alignment/
```

主要输入：

```text
--input-dir <fasta_dir>
```

主要输出：

```text
output/intermediates/initial_network/initial_protein_network.tsv
```

### 7.1 映射表

程序会将蛋白 ID 映射为整数 ID，后续网络文件只使用整数 ID，以节省内存。

输出文件：

```text
output/intermediates/mappings/genomes.tsv
output/intermediates/mappings/proteins.tsv
output/intermediates/mappings/protein_sequences.faa
```

`proteins.tsv` 字段：

```text
protein_index
protein_id
genome_index
genome_id
local_protein_id
```

`protein_sequences.faa` 是后续代表序列提取和 CC FASTA 生成的序列索引文件。

### 7.2 小世界基因组网络

Stage 1 不是对所有基因组两两比对，而是先把基因组作为节点构建 Newman-Watts-Strogatz 小世界网络。

参数：

```text
--k       默认 n/4；如果不是偶数，在可行时 k+1 调整为偶数
--p       默认 0.2
--seed    默认 42
```

输出：

```text
output/genome_network/genome_edges.tsv
output/genome_network/genome_network_metrics.json
```

屏幕和日志会输出：

```text
节点数
边数
是否连通
连通分量数量
平均路径长度
平均聚类系数
```

程序不强制小世界网络连通，用户可通过调整 `k` 和 `p` 控制。

### 7.3 基因组对比对

小世界网络中的每条基因组边会展开为两个有向比对任务：

```text
genome A -> genome B
genome B -> genome A
```

比对工具：

```text
--align-method diamond   默认
--align-method blastp
--align-method mmseqs2
```

并行策略：

```text
--threads 给出总线程数
程序自动拆分 parallel_jobs 和 threads_per_job
单任务线程数最小 1，默认最大 4
```

如果是跨 CC all-to-all 补边任务，单任务线程数固定为 1，以提高并行任务数。

### 7.4 hit 过滤与权重

默认过滤：

```text
--min-identity 20.0
--min-coverage 0.5
--max-evalue 1e-5
```

这些条件同时满足时 hit 才保留。

边权策略：

```text
--weighting identity             weight = identity / 100
--weighting bitscore             weight = bitscore
--weighting evalue               weight = -log10(evalue)
--weighting normalized_bitscore  weight = 经 OrthoFinder 风格长度/基因组对偏差校正的 bitscore
```

默认：

```text
normalized_bitscore
```

### 7.5 断点续跑

每个基因组对比对任务输出：

```text
output/intermediates/alignments/<source>__<target>/
  raw_hits.tsv
  hits.tsv
  status.json
```

复用已完成任务时会检查：

```text
job_id
query_genome_index
subject_genome_index
query_genome_id
subject_genome_id
align_method
过滤参数
权重参数
hits.tsv 是否存在
status.json 是否为 done
```

如果加 `--force`，会强制重跑已完成任务。

### 7.6 初始网络文件

初始网络文件为 `output/intermediates/initial_network/initial_protein_network.tsv`。

字段：

```text
source_protein_index
target_protein_index
weight
identity
coverage
evalue
bitscore
```

该文件仍保留有向 hit 信息，第二阶段 RBH / GBR 需要使用方向信息。

生成该文件时，程序会逐个读取已完成比对任务的 `hits.tsv` 并直接写入初始网络，只保留累计边数，不再把所有 hit 先合并成一个完整 Python 列表，从而降低第一阶段末尾的峰值内存。

## 八、Stage 2：网络优化

相关目录：

```text
nwnet/network_optimization/
```

主要输入：

```text
output/intermediates/initial_network/initial_protein_network.tsv
output/intermediates/mappings/proteins.tsv
output/intermediates/mappings/protein_sequences.faa
```

主要输出：

```text
output/intermediates/network_optimization/optimized_network.tsv
```

### 8.1 基础网络方法

参数：

```text
--network-method RBH
--network-method cutoff
--network-method GBR
--network-method GBR_MAD
```

默认：

```text
RBH
```

### 8.2 RBH

规则：

1. 对每个 query 蛋白，按目标基因组分别寻找 best hit。
2. 并列最高权重的 hit 全部保留为 best hits。
3. 只有 `A -> B` 和 `B -> A` 互为 best hit 时，保留该蛋白对。
4. 最后合并为无向边，重复方向保留最大权重。

### 8.3 Cutoff

规则：

```text
保留所有 weight >= --min-weight 的边
```

默认：

```text
--min-weight 0.2
```

### 8.4 GBR

GBR 使用类似 OrthoFinder `ConnectAllBetterThanAnOrtholog` 的动态阈值思想。

规则：

1. 先根据有向 hit 判断真实 RBH。
2. 对每个 query 蛋白，取其所有 RBH hit 中最低的 `weight` 作为该 query 的动态阈值。
3. 保留该 query 所有 `weight >= query_threshold` 的 hit。
4. 如果 query 没有任何 RBH，则使用其最佳外部 hit 加极小值作为阈值，避免仅凭单向 best hit 连边。
5. 最后合并为无向边。

当前 GBR 复用第一阶段的 `weight` 字段。如果希望更接近 OrthoFinder 的 bitscore 思路，可测试：

```text
--weighting bitscore
```

### 8.5 Connected Components

基础网络生成后，程序默认使用 Union-Find 划分 connected components，以减少 CC 划分阶段的内存占用。

输出：

```text
output/intermediates/network_optimization/metrics/connected_components.tsv
```

字段：

```text
cc_id
protein_count
edge_count
```

### 8.6 代表序列选择

小于阈值的 CC 不挑选代表序列：

```text
--min-cc-size-for-representatives 5
```

代表序列数量：

```text
ceil(sqrt(CC_size))
```

并限制在：

```text
1 到 --max-representatives
```

默认：

```text
--max-representatives 5
```

选择规则：

1. 计算 CC 内每个节点 weighted degree。
2. 按 weighted degree 从高到低排序。
3. 按层分组，每层选 weighted degree 最高节点。
4. 并列时选择 protein_index 更小者，保证结果可复现。

输出：

```text
output/intermediates/network_optimization/representatives.tsv
output/intermediates/network_optimization/representatives.faa
```

### 8.7 代表序列跨 CC 补边

所有代表序列会被放在一起比对。

只保留来自不同 CC 的 hit。

如果两个代表序列通过阈值，则在这两个代表蛋白之间添加边。

输出：

```text
output/intermediates/network_optimization/representative_hits.tsv
```

### 8.8 Meta-component 与跨 CC all-to-all

代表序列补边后，程序构建 CC meta-graph。

跳过：

```text
--skip-largest-meta-components 3
--max-meta-component-protein-count 5000
```

然后只对代表序列直接支持的 CC pair 做跨 CC all-to-all，不再对同一 meta-component 内所有 CC 两两展开。

输出：

```text
output/intermediates/network_optimization/cc_pair_alignments/
output/intermediates/network_optimization/cc_fastas/
output/intermediates/network_optimization/cc_databases/
```

这一步使用无向网络逻辑，补边结果最终合并为无向边，因此不需要额外做双向重复比对。

### 8.8.1 第二部分性能与内存优化

第二部分已经针对大数据集做了几处提速和降内存：

- `RBH / GBR` 过滤时先建立 `protein_index -> genome_index` 映射，避免在超大边表里重复查对象属性。
- `initial_protein_network.tsv` 采用多遍流式扫描，统计边数、建立 RBH/GBR best-hit 索引和最终筛选都从文件迭代读取，不再把完整初始边表常驻为 `initial_edges`。
- best hit 记录不再使用会自动创建空集合的默认字典，减少无效对象分配。
- connected components 使用 Union-Find，不再为 CC 划分构造完整邻接集合；Jaccard 按最终无向网络的 connected component 分块计算，每次只为一个 CC 构造排序邻接表。
- 跨 CC all-to-all 任务只构造一次 `genome_index` 映射并复用。
- 高频记录对象使用 `slots`，减少每个边对象、hit 对象和蛋白对象的额外内存。
- 第二部分过滤后的基础边表使用轻量 `WeightedEdge(source, target, weight)`，不再携带后续优化不使用的 identity、coverage、evalue、bitscore。
- `RBH / GBR` 在判断保留边时直接维护无向边最大权重表，不再先构造完整 retained 边列表再二次去重，减少基础网络筛选阶段的峰值内存。
- `RBH / GBR` 的 best-hit 索引和无向边去重索引使用 packed integer key，不再使用 `(source, target)` 元组作为字典键；这不改变结果，只减少高频 key 对象的内存。
- `cutoff` 方法直接以生成器进入无向去重，避免额外构造过滤临时列表。
- `deduplicated_edge_count` 是纯统计指标，不影响网络构建结果；当前已移除该统计，避免为了一个指标额外维护大规模无向边集合。
- 基础网络筛选后先写出 `base_network.tsv` 检查点，后续步骤再按需读取该文件；Stage 2 不再通过函数返回值长期持有基础网络大列表。
- 大边表在后续不再需要时立即释放；Jaccard 在同一边表中逐条替换，并按 CC 分块释放临时邻接结构，避免额外保留完整副本。
- 写出优化网络和 MCL 输入网络时使用原地排序，减少 `sorted(...)` 产生的临时完整列表。
- 大对象删除后会调用统一的内存释放函数：先执行 Python GC，在 Linux/glibc 环境下再尝试 `malloc_trim(0)`，让已释放内存更快归还给操作系统。

这些优化不改变结果，只减少 Python 层开销和峰值内存。

### 8.9 Jaccard 权重优化

补边完成后，对每条边进行 Jaccard 权重修饰：

```text
final_weight = base_weight * (1 + jaccard)
```

其中：

```text
jaccard = u 和 v 的共同邻居数量 / u 和 v 的所有邻居数量
```

当前不做额外归一化，直接使用修饰后的权重。

Jaccard 按最终无向网络的 connected component 分块计算。不同 CC 之间没有边，因此某条边两端节点的邻居只会落在同一个 CC 内，分块计算不会改变 Jaccard 值，但可以避免一次性构造全网络邻接结构。

最终输出为 `output/intermediates/network_optimization/optimized_network.tsv`。

字段：

```text
source_protein_index
target_protein_index
final_weight
```

### 8.10 网络优化指标

```text
output/intermediates/network_optimization/metrics/network_optimization_metrics.json
```

包含：

```text
network_method
input_edge_count
base_edge_count
base_cc_count
skipped_small_cc_count
representative_count
representative_edge_count
meta_component_count
skipped_meta_component_count
cc_pair_job_count
cc_pair_added_edge_count
optimized_edge_count
optimized_weight_min
optimized_weight_max
```

## 九、Stage 3：MCL 聚类

相关目录：

```text
nwnet/mcl/
```

主要输入为 `output/intermediates/network_optimization/optimized_network.tsv`。

主要输出：

```text
output/intermediates/mcl/<mcl_mode>/clusters.tsv
```

字段：

```text
cluster_id
protein_index
```

### 9.1 Global MCL

参数：

```text
--mcl-mode global
--inflation 1.2
```

Global MCL 将整个优化网络直接交给 MCL 聚类。为了降低内存压力，global 模式不会把完整 `optimized_network.tsv` 读成 Python 边对象列表，而是流式写出 MCL abc 输入文件：

```text
output/intermediates/mcl/global/input_network.tsv
```

随后程序直接把该 abc 文件传给外部 `mcl --abc`。

Adaptive MCL 需要在 Python 中分析 CC 结构，但不会一次性读入完整优化网络边表。程序会流式扫描 `optimized_network.tsv`：第一遍用 Union-Find 划分 CC，第二遍只把大 CC 的内部边写入独立 `.abc` 分片；Louvain 决策只读取当前 CC 分片，外部 MCL 也直接使用该 `.abc` 文件。

MCL 线程数：

```text
--threads
```

即 global MCL 会把总线程数作为 MCL 线程数。

输出：

```text
output/intermediates/mcl/global/clusters.tsv
output/intermediates/mcl/global/input_network.tsv
output/intermediates/mcl/global/mcl_params.json
```

### 9.2 Adaptive MCL

默认：

```text
--mcl-mode adaptive
```

Adaptive MCL 先在 `optimized_network.tsv` 上流式划分 connected components。

小 CC 直接作为一个 cluster 输出：

```text
--min-cc-size-for-adaptive-mcl 10
```

大 CC 进行 Louvain 模块度分析。

如果：

```text
Q < --modularity-threshold
```

则使用默认 inflation：

```text
--inflation 1.2
```

如果：

```text
Q >= --modularity-threshold
```

则使用自适应 inflation。

默认模块度阈值：

```text
--modularity-threshold 0.3
```

### 9.3 自适应 inflation

公式：

```text
I_base = I_max - (I_max - I_min) * sqrt(density)
```

默认：

```text
--inflation-min 1.2
--inflation-max 1.5
```

含义：

```text
高密度子图 -> inflation 接近 1.2，避免过度切分
低密度子图 -> inflation 接近 1.5，加强切分
```

### 9.3.1 核心单拷贝家族的基因组覆盖度前置判断

在 Louvain 模块度分析之前，程序会先利用 `output/intermediates/mappings/proteins.tsv` 中的 `protein_index -> genome_index` 映射，统计每个大 CC 的基因组覆盖情况：

```text
genome_coverage_fraction = CC 内出现过的基因组数 / 基因组总数
single_copy_fraction     = CC 内恰好 1 份拷贝的基因组数 / CC 内出现过的基因组数
```

如果：

```text
genome_coverage_fraction >= --genome-coverage-threshold
single_copy_fraction     >= --single-copy-threshold
```

则判定该 CC 是天然的核心单拷贝直系同源家族，直接使用默认 inflation（`--inflation`），**跳过 Louvain 模块度分析**，避免大而稀疏的核心家族被拓扑指标（密度/模块度）误判为需要强力拆分。该前置判断只影响 inflation 的选择方式，最终仍会用选定的 inflation 调用一次 MCL。

默认阈值：

```text
--genome-coverage-threshold 0.9
--single-copy-threshold 0.9
```

若某个 CC 内相当一部分基因组贡献了 2 份及以上拷贝（提示存在真实的谱系内基因复制），`single_copy_fraction` 会明显低于阈值，不会触发该前置判断，会正常进入 Louvain / 自适应 inflation 流程。若不提供基因组映射（`proteins_tsv` 未配置或文件不存在），该前置判断自动禁用，行为退化为纯拓扑判断。

### 9.4 Adaptive MCL 输出

```text
output/intermediates/mcl/adaptive/clusters.tsv
output/intermediates/mcl/adaptive/mcl_params.json
output/intermediates/mcl/adaptive_cc_edges/
output/intermediates/mcl/adaptive_jobs/
output/intermediates/mcl/_stage_runner/
output/intermediates/mcl/metrics/adaptive_cc_metrics.tsv
output/intermediates/mcl/metrics/mcl_metrics.json
```

`output/intermediates/mcl/adaptive_jobs/cc_<cc_id>/status.json` 用于 adaptive MCL 断点续接。复用缓存时会同时校验：

```text
cc_id
node_signature
edge_signature
parameters
clusters.tsv 是否存在
status 是否为 done
```

其中 `node_signature` 对应当前 CC 的 protein index 集合，`edge_signature` 对应当前 CC 内部边和边权，`parameters` 对应会影响 MCL 输出的参数。旧版本或旧参数留下的缓存如果签名不匹配，会自动重新计算，不会直接混入当前 `clusters.tsv`。

`adaptive_cc_metrics.tsv` 字段：

```text
cc_id
protein_count
edge_count
density
modularity
community_count
inflation
genome_coverage_fraction
single_copy_fraction
mcl_action
```

`mcl_action` 可能为：

```text
skip_small_cc
core_single_copy_override
default_inflation
adaptive_inflation
```

其中 `core_single_copy_override` 表示该 CC 命中了 9.3.1 节描述的基因组覆盖度前置判断。

## 十、Stage 4：Orthogroup 结果输出

相关目录：

```text
nwnet/orthogroups/
```

主要输入：

```text
output/intermediates/mcl/<mcl_mode>/clusters.tsv
output/intermediates/mappings/genomes.tsv
output/intermediates/mappings/proteins.tsv
```

第四阶段读取 `proteins.tsv` 时只保留输出所需的 `protein_index`、`protein_id`、`genome_index`，不再为每个蛋白常驻保存 `genome_id` 和 `local_protein_id`。基因组列名仍来自 `genomes.tsv`。

输出目录：

```text
output/Orthogroups/
```

### 10.1 OG 编号与排序

主 Orthogroups 只保留多基因簇。

排序规则：

1. 按 cluster 大小从大到小排序。
2. 大小相同则按原始 cluster_id 从小到大排序。
3. 重新编号为 `OG0000000`、`OG0000001` 等。

OG 内基因排序：

1. 按 genome_index 从小到大。
2. 同一基因组内按 protein_index 从小到大。

### 10.2 Orthogroups.txt

```text
output/Orthogroups/Orthogroups.txt
```

格式：

```text
OG0000000: geneA geneB geneC
```

示例：

```text
OG0000000: GCA_000599645.1|ORF_00001 GCA_000662395.1|ORF_00003
```

### 10.3 Summary.txt

```text
output/Orthogroups/Summary.txt
```

字段：

```text
Type
Coverage
OrthogroupCount
```

分类规则：

```text
Core      >=99%
SoftCore  >=95% and <99%
Shell     >=15% and <95%
Cloud     <15%
```

这里统计的是每一类中满足覆盖比例的 OG 数量。

### 10.4 Singlecopy.csv

```text
output/Orthogroups/Singlecopy.csv
```

若某个 OG 在每个基因组中恰好 1 个基因，则列入单拷贝列表。

### 10.5 UnassignedGenes.txt

```text
output/Orthogroups/UnassignedGenes.txt
```

包含：

```text
没有出现在 clusters.tsv 中的 protein
出现在 clusters.tsv 中但所在 cluster 只有 1 个成员的 protein
```

该行为参考 OrthoFinder：主 `Orthogroups.txt` 只保留多基因簇，单基因簇单独报告为未分配基因。

### 10.6 Orthogroups.GeneCount.tsv

```text
output/Orthogroups/Orthogroups.GeneCount.tsv
```

格式：

```text
Orthogroup    Genome1    Genome2    Genome3    Total
OG0000000     1          1          1          3
OG0000001     2          0          1          3
```

### 10.7 OutputStats.json

```text
output/Orthogroups/OutputStats.json
```

包含：

```text
genome_count
protein_count
mcl_cluster_count
orthogroup_count
unassigned_gene_count
core_orthogroup_count
softcore_orthogroup_count
shell_orthogroup_count
cloud_orthogroup_count
singlecopy_orthogroup_count
benchmark_export
benchmark_pair_count
```

### 10.8 Benchmark pairwise 输出

参数：

```text
--benchmark-export pairwise
```

输出：

```text
output/Orthogroups/Benchmark/ortholog_pairs.tsv
```

格式：

```text
proteinA<TAB>proteinB
```

无表头。

只输出不同基因组之间的 protein pair，同一基因组内 paralog pair 不输出。

## 十一、关键参数汇总

### 11.1 输入输出

```text
--input-dir      输入 FASTA 目录
--output-dir     输出目录
--force          强制重跑已完成任务，并允许已有最终结果目录
--keep-intermediates
                 兼容旧命令的保留参数；当前版本默认保留过程文件
--clean-intermediates
                 成功完成后删除 intermediates/，只保留 Orthogroups/ 和 nwnet.log
```

### 11.2 比对参数

```text
--align-method   diamond / blastp / mmseqs2，默认 diamond
--threads           总线程数
--min-identity   默认 20.0
--min-coverage   默认 0.5
--max-evalue     默认 1e-5
--weighting      identity / bitscore / evalue / normalized_bitscore，默认 normalized_bitscore
```

### 11.3 小世界网络参数

```text
--k              默认 n/4，奇数时尽量调整为偶数
--p              默认 0.2
--seed           默认 42
```

### 11.4 网络优化参数

```text
--network-method                         RBH / cutoff / GBR / GBR_MAD，默认 RBH
--min-weight                             cutoff 方法阈值，默认 0.2
--min-cc-size-for-representatives        默认 5
--max-representatives                    默认 5
--skip-largest-meta-components           默认 3
--max-meta-component-protein-count       默认 5000
--cross-cc-weight-discount               默认 0.01（跨 CC 补边权重折扣；1.0 表示不折扣）
```

### 11.5 MCL 参数

```text
--mcl-mode                         global / adaptive，默认 adaptive
--mcl-executable                   默认 mcl
--inflation                        默认 1.2
--min-cc-size-for-adaptive-mcl     默认 10
--modularity-threshold             默认 0.3
--inflation-min                    默认 1.2
--inflation-max                    默认 1.5
--genome-coverage-threshold        默认 0.9
--single-copy-threshold            默认 0.9
```

### 11.6 结果导出参数

```text
--benchmark-export none
--benchmark-export pairwise
```

## 十二、日志与进度

程序所有关键屏幕输出都会写入：

```text
output/nwnet.log
```

包括：

```text
输入目录、输出目录
线程数
比对工具
MCL 模式
preflight 结果
每个阶段开始和结束
小世界网络参数和指标
比对任务进度条
跨 CC all-to-all 进度条
Adaptive MCL 大 CC 分析进度条
每阶段耗时
总耗时
```

## 十三、断点续跑与 force

可断点续跑的部分：

```text
Stage 1 基因组对比对任务
Stage 2 跨 CC all-to-all 任务
Stage 3 adaptive MCL job
```

如果没有 `--force`，程序会尽量复用已完成任务，但复用前会校验任务身份和关键参数。

其中 Stage 3 adaptive MCL job 会额外校验：

```text
当前 CC 节点集合签名 node_signature
当前 CC 内部边与边权签名 edge_signature
MCL 相关参数 parameters
clusters.tsv 是否存在
status.json 是否为 done
```

因此，如果前序网络、CC 划分或 MCL 参数发生变化，旧的 `adaptive_jobs/cc_<cc_id>/` 目录不会被误复用，而是会重新运行对应 CC 的 MCL。

如果加 `--force`：

```text
强制重跑可断点续接任务
允许在已有最终 Orthogroups 结果目录上重新运行
```

为了避免无意识复用或覆盖最终结果，如果检测到：

```text
<output_dir>/Orthogroups/ 中已有文件
```

且没有 `--force`，程序会终止并提示用户。

## 十四、推荐测试策略

### 14.1 快速功能测试

小数据集可使用默认参数：

```bash
nwnet run \
  --input-dir test_faa \
  --output-dir test_result \
  --threads 8
```

### 14.2 对比 RBH 与 GBR

```bash
nwnet run \
  --input-dir test_faa \
  --output-dir result_rbh \
  --threads 32 \
  --network-method rbh
```

```bash
nwnet run \
  --input-dir test_faa \
  --output-dir result_gbr \
  --threads 32 \
  --network-method GBR
```

### 14.3 对比 global 与 adaptive MCL

```bash
nwnet run \
  --input-dir test_faa \
  --output-dir result_global \
  --threads 32 \
  --mcl-mode global \
  --inflation 1.2
```

```bash
nwnet run \
  --input-dir test_faa \
  --output-dir result_adaptive \
  --threads 32 \
  --mcl-mode adaptive
```

### 14.4 生成 benchmark pairwise 文件

```bash
nwnet run \
  --input-dir test_faa \
  --output-dir result_benchmark \
  --threads 32 \
  --benchmark-export pairwise
```

## 十五、代码模块总览

```text
nwnet/
  cli.py                 命令行入口
  parameters.py          全流程参数定义与 CLI 注册
  pipeline.py            总流程调度
  stage_runner.py        Stage 2 / Stage 3 内部子进程入口
  preflight.py           工具预检查

  core/
    models.py            通用数据结构
    io_utils.py          通用 IO
    memory.py            阶段间内存释放与 Linux malloc_trim
    scheduler.py         线程自动调度
    progress.py          日志和进度条
    signatures.py        节点集合签名

  alignment/
    base.py              比对后端基类和外部命令执行
    factory.py           align_method 到后端的选择
    diamond.py           DIAMOND 后端
    blastp.py            BLASTP 后端
    mmseqs.py            MMseqs2 后端
    hits.py              hit 解析、过滤、权重计算

  initial_network/
    pipeline.py          第一阶段主流程
    fasta.py             FASTA 解析与 ID 规范化
    mapping.py           整数 ID 映射和序列索引输出
    small_world.py       Newman-Watts-Strogatz 小世界网络
    jobs.py              基因组对比对任务状态

  network_optimization/
    pipeline.py          第二阶段主流程
    graph_io.py          网络和映射表读写
    base_filters.py      RBH / cutoff / GBR
    graph_utils.py       CC、weighted degree、Jaccard
    representatives.py   代表序列选择
    sequences.py         按 protein_index 提取序列
    meta_graph.py        CC meta-graph 和补边任务生成
    jobs.py              跨 CC all-to-all 任务状态

  mcl/
    pipeline.py          第三阶段主流程
    graph_io.py          optimized network 与 clusters 读写
    louvain.py           igraph Louvain 和模块度
    adaptive.py          adaptive inflation 决策
    mcl_runner.py        外部 MCL 调用
    jobs.py              adaptive MCL job 状态

  orthogroups/
    pipeline.py          第四阶段主流程
    loader.py            genomes/proteins/clusters 读取
    summary.py           OG 排序、分类、单拷贝判断
    writer.py            Orthogroups 输出文件写入
    benchmark.py         pairwise benchmark 导出
```

## 十六、compare 子命令：Orthogroup 结果比较

`nwnet compare` 用于比较两组聚类（Orthogroups）结果之间的一致性与差异，典型使用场景包括：

```text
1. NWNet 结果 vs OrthoFinder（或其他工具）结果的一致性评估；
2. NWNet 同一数据集在不同参数（如 inflation、GBR_MAD 阈值）下的结果对比；
3. 任意两个聚类/分组结果（不局限于同源群）的划分一致性评估。
```

相关代码：

```text
nwnet/parameters.py        add_compare_arguments / CompareParameters
nwnet/cli.py                compare 子命令执行入口
nwnet/compare/loader.py     输入文件解析与格式自动识别
nwnet/compare/metrics.py    ARI / AMI / NMI / FMI / V-Measure、Jaccard 匹配、Split/Merge 检测
nwnet/compare/report.py     终端摘要 / Markdown 报告 / JSON / TSV 导出
```

### 16.1 基本用法

```bash
nwnet compare \
    -a path/to/nwnet_result \
    -b path/to/orthofinder_result \
    --name-a NWNet \
    --name-b OrthoFinder \
    -o ./comparison_report
```

### 16.2 主要参数

```text
-a, --input-a           数据集 A 路径（文件或目录），必需
-b, --input-b           数据集 B 路径（文件或目录），必需
-o, --output-dir        详细报告输出目录；省略时仅打印终端摘要
--name-a / --name-b     数据集显示名称，默认 Dataset_A / Dataset_B
--format-a / --format-b auto / txt / nwnet_txt / orthofinder_tsv / two_column_tsv，默认 auto
--unassigned-mode       ignore（默认，仅在基因交集上计算指标）/ singleton（并集，仅一侧出现的基因视为单元素簇）
--min-split-genes       Split/Merge 事件判定的最小重叠基因数，默认 2
--min-split-ratio       Split/Merge 事件判定的最小重叠占比，默认 0.1
-f, --force             输出目录已存在且非空时强制覆盖
```

### 16.3 支持的输入格式

```text
NWNet / MCL 列表格式：       OG0000000: geneA geneB geneC
OrthoFinder 矩阵格式：       表头 Orthogroup<TAB>Genome1<TAB>Genome2...，单元格内基因用逗号分隔
通用两列映射格式：            gene_id<TAB>cluster_id（或反过来，自动判断）
```

`-a`/`-b` 可直接指定文件，也可指定目录，程序会自动探测标准文件名（`Orthogroups/Orthogroups.txt`、`Orthogroups.tsv`、`clusters.tsv` 等）。若传入 OrthoFinder 顶层工作目录，需显式指定到 `Results_<日期>` 子目录，程序不会自动向下递归查找。

### 16.4 评价指标

```text
ARI    Adjusted Rand Index，成对基因关系重合度（校正随机期望）
AMI    Adjusted Mutual Information，互信息（校正随机期望）
NMI    Normalized Mutual Information，归一化互信息
FMI    Fowlkes-Mallows Index，Precision 与 Recall 的几何平均
Homogeneity   B 中每个簇是否只来自 A 的单一类别
Completeness  A 中每个类别是否都落在 B 的同一簇中
V-Measure     Homogeneity 与 Completeness 的调和平均
```

此外还会计算双向 Jaccard 重叠分布（Exact Match / High / Moderate / Low Overlap）以及 Split（A 中一簇在 B 中被拆分）与 Merge（A 中多簇在 B 中被合并）事件明细。

### 16.5 输出内容

```text
终端摘要             始终打印
report.md            完整 Markdown 报告
summary.json         结构化摘要，便于脚本解析
og_matches_a_to_b.tsv   A 中每簇在 B 中的最佳匹配明细
split_events.tsv     Split 事件明细
merge_events.tsv     Merge 事件明细
```

以上文件仅在指定 `-o/--output-dir` 时生成。

详细说明参见：

```text
docs/reports/nwnet-compare-user-guide.zh.md
```

## 十七、pan 子命令：泛基因组结构分析

`nwnet pan` 用于对单个聚类（Orthogroups）结果进行泛基因组（Pan-genome）结构分析，涵盖描述性统计与可视化，典型使用场景包括：

```text
1. 将 NWNet（或 OrthoFinder 等其他工具）的 Orthogroups 结果分类为 Core / SoftCore / Shell / Cloud；
2. 评估泛基因组是开放（open）还是封闭（closed）（基于 Heaps' Law 拟合累积曲线）；
3. 定位每个基因组的私有基因（genome-specific genes），辅助发现组装异常或高度特化的菌株。
```

相关代码：

```text
nwnet/parameters.py     add_pan_arguments / PanParameters
nwnet/cli.py             pan 子命令执行入口
nwnet/pan/loader.py      基因组归属推断（genome-map / OrthoFinder 列名 / 基因 ID 前缀）
nwnet/pan/stats.py       Core/SoftCore/Shell/Cloud 分类、单拷贝核心、基因组统计、簇大小分布
nwnet/pan/curve.py       累积曲线抽样与 Heaps' Law 拟合
nwnet/pan/plot.py        matplotlib 绘图（累积曲线、分类占比、大小分布、存在缺失热图、私有基因）
nwnet/pan/report.py      终端摘要 / Markdown 报告 / JSON / CSV / TSV 导出
```

### 17.1 基本用法

```bash
nwnet pan \
    -i path/to/orthogroups_result \
    -o ./pan_report
```

### 17.2 主要参数

```text
-i, --input              Orthogroups 结果路径（文件或目录），必需
-o, --output-dir         报告输出目录，必需
--format                 auto / txt / nwnet_txt / orthofinder_tsv / two_column_tsv，默认 auto
--genome-map             可选的 gene_id<TAB>genome 两列映射文件，优先于自动推断
--genome-delimiter       自动推断基因组前缀时尝试的分隔符（默认 "_"，若无法产生合理分组会自动尝试 "|"）
--core-threshold         Core 分类阈值，默认 0.99
--softcore-threshold     SoftCore 分类阈值，默认 0.95
--shell-threshold        Shell 分类阈值（低于此即 Cloud），默认 0.15
--curve-permutations     累积曲线随机排列次数，默认 100
--seed                   随机种子（累积曲线抽样与热图抽样共用），默认 42
--fit-heaps / --no-fit-heaps   是否拟合 Heaps' Law，默认拟合
--heatmap-sample-frac    热图中 Shell/Cloud 簇的随机抽样比例，默认 0.2
--heatmap-core-cap       热图中 Core/SoftCore 簇的最多展示数量，默认不限制
--plots                  all / none / 逗号分隔子集 {curve,pie,freq,heatmap,private}，默认 all
--plot-format            png / pdf / svg，默认 png
-f, --force              输出目录已存在且非空时强制覆盖
```

### 17.3 基因组归属推断

```text
1. 若提供 --genome-map：优先使用该文件的映射（必须覆盖全部基因，否则报错）；
2. 否则若输入为 OrthoFinder 矩阵格式（orthofinder_tsv）：直接使用表头列名作为基因组名；
3. 否则按 --genome-delimiter 对基因 ID 取前缀作为基因组名；若指定的分隔符无法产生
   合理分组（distinct 前缀数 <= 1 或 >= 基因总数），会自动尝试常见分隔符（如 "|"）；
   仍无法推断时报错，提示改用 --genome-map。
```

### 17.4 分类与统计指标

```text
Core       基因组存在覆盖率 >= core-threshold（默认 99%）
SoftCore   基因组存在覆盖率 >= softcore-threshold（默认 95%）
Shell      基因组存在覆盖率 >= shell-threshold（默认 15%）
Cloud      基因组存在覆盖率 < shell-threshold
```

此外还计算：单拷贝 Core OG 数量、簇大小分布（singleton / 2-5 / 6-20 / 21-100 / >100）、每个基因组的总基因数/参与 OG 数/私有基因数，以及基于 Heaps' Law（`pan_size(N) = kappa * N^gamma`）对累积曲线的拟合，用 gamma 值判断泛基因组是 open 还是 closed。

### 17.5 输出内容

```text
终端摘要                       始终打印
report.md                      完整 Markdown 报告
summary.json                   结构化摘要，便于脚本解析
gene_presence_absence.csv      OG x 基因组 存在/缺失矩阵（类似 Roary 输出）
private_genes_per_genome.tsv   每个基因组的私有基因/私有 OG 明细
plots/rarefaction_curve.png    Pan/Core 累积曲线（含 Heaps' Law 拟合曲线）
plots/pan_categories.png       Core/SoftCore/Shell/Cloud 占比饼图与柱状图
plots/og_size_distribution.png OG 大小分布直方图
plots/presence_heatmap.png     基因存在/缺失热图（Shell/Cloud 按比例随机抽样）
plots/private_genes_per_genome.png  每基因组私有基因数量柱状图
```

以上文件均在指定 `-o/--output-dir` 时生成；`--plots none` 可跳过所有绘图，仅生成文本/表格类报告。

详细说明参见：

```text
docs/reports/nwnet-pan-user-guide.zh.md
```

## 十八、phylo 子命令：基于单拷贝核心基因的 supermatrix 物种树

`nwnet phylo` 用于基于 single-copy core 直系同源基因构建一棵简单的 supermatrix 物种树，流程编排设计上刻意保持简单，不重新实现比对/建树算法，而是依次调用成熟的第三方工具完成核心步骤：

```text
1. 复用 pan 模块的逻辑，从 Orthogroups 结果中筛选出 single-copy core 直系同源基因；
2. 对每个基因，用 mafft 做多序列比对；
3. 用 trimAl 对比对结果做质量修剪；
4. 将所有修剪后的单基因比对按基因组名首尾串联成一个 supermatrix；
5. 用 FastTree 对 supermatrix 建一棵近似最大似然树，输出 Newick 格式。
```

相关代码：

```text
nwnet/parameters.py      add_phylo_arguments / PhyloParameters
nwnet/cli.py              phylo 子命令执行入口
nwnet/phylo/loader.py     基因序列加载、single-copy 核心基因筛选、氨基酸/核苷酸类型检测
nwnet/phylo/external.py   外部工具（mafft/trimAl/FastTree）查找与 subprocess 执行封装
nwnet/phylo/align.py      mafft 比对封装
nwnet/phylo/trim.py       trimAl 修剪封装
nwnet/phylo/concat.py     多基因比对拼接为 supermatrix，含 partition 信息
nwnet/phylo/tree.py       FastTree 建树封装
nwnet/phylo/report.py     编排全流程、终端摘要 / Markdown 报告 / JSON 导出
```

### 18.1 依赖说明

`mafft`、`trimAl`、`FastTree` 均为外部命令行工具，不通过 pip 安装，需要用户自行安装（如通过 conda：`conda install -c bioconda mafft trimal fasttree`），并确保其在 `PATH` 中，或通过 `--mafft-bin`/`--trimal-bin`/`--fasttree-bin` 显式指定可执行文件路径。启动时会先检测这三个工具是否可用，缺失时会给出清晰报错而不是等到中途才失败。

### 18.2 基本用法

```bash
nwnet phylo \
    -i path/to/orthogroups_result \
    --fasta-dir path/to/genome_fasta_dir \
    -o ./phylo_report
```

其中 `--fasta-dir` 是原始蛋白（或核酸）FASTA 所在目录（即 `nwnet run` 的输入目录格式：每个基因组一个 FASTA 文件），用于提取 single-copy core 基因的实际序列。

### 18.3 主要参数

```text
-i, --input              Orthogroups 结果路径（文件或目录），必需
--fasta-dir              原始基因组蛋白/核酸 FASTA 所在目录，必需
-o, --output-dir         报告与结果输出目录，必需
--format                 auto / txt / nwnet_txt / orthofinder_tsv / two_column_tsv，默认 auto
--genome-map             可选的 gene_id<TAB>genome 两列映射文件，优先于自动推断
--genome-delimiter       自动推断基因组前缀时尝试的分隔符，默认 "_"
--core-threshold         用于判定 single-copy core 的 Core 分类阈值，默认 0.99
--max-genes              用于建树的 single-copy core 基因数量上限（超出则随机抽样），默认不限制
--min-genes              建树所需的最少可用 single-copy core 基因数，默认 4（不足则报错）
--trimal-mode            trimAl 修剪模式（automated1/gappyout/strict/strictplus/nogaps/noallgaps），默认 automated1
--mafft-bin              mafft 可执行文件路径或命令名，默认 mafft
--trimal-bin             trimal 可执行文件路径或命令名，默认 trimal
--fasttree-bin           FastTree 可执行文件路径或命令名，默认 FastTree
--threads                传给 mafft 的线程数（mafft --thread），默认 1
--jobs                   并行处理的单基因比对/修剪任务数，默认 1
--keep-intermediates / --no-keep-intermediates   是否保留每个基因的原始/比对/修剪中间文件，默认保留
--seed                   --max-genes 触发随机抽样时使用的随机种子，默认 42
-f, --force              输出目录已存在且非空时强制覆盖
```

### 18.4 输出内容

```text
终端摘要                     始终打印
report.md                    完整 Markdown 报告（含建树使用的基因数、supermatrix 长度、Newick 树文本等）
summary.json                 结构化摘要，便于脚本解析
supermatrix.fasta             拼接后的 supermatrix（每个基因组一条序列）
partitions.txt                各基因在 supermatrix 中的坐标区间（orthogroup、start、end、length）
tree.nwk                      FastTree 输出的 Newick 格式物种树
gene_alignments/               每个基因的原始/比对/修剪 FASTA 文件（--keep-intermediates 时生成，便于排查某个基因比对质量问题）
```

### 18.5 设计取舍

```text
1. 仅要求 single-copy core 基因在所有基因组中都恰好存在 1 份拷贝（100% 覆盖），不接受部分缺失后用 gap 填充，以避免 supermatrix 出现大段 gap 影响树的准确性；
2. 不做模型选择、bootstrap 支持率检验、多基因树一致性分析等复杂功能，只做“比对 -> 修剪 -> 拼接 -> 建树”这条最短路径；
3. 如果后续需要更严谨的系统发育分析（如调用 iqtree/raxml、支持率检验、物种树/基因树协调等），计划用单独的子程序实现，不在 phylo 范围内继续叠加复杂度。
```

详细说明参见：

```text
docs/reports/nwnet-phylo-user-guide.zh.md
```

## 十九、当前测试状态

当前单元测试命令：

```bash
python -m unittest discover -s tests -v
```

当前测试结果：

```text
Ran 125 tests
OK
```

> 说明：`nwnet phylo` 的端到端集成测试依赖真实的 `mafft`/`trimal`/`FastTree` 可执行文件；若测试环境的 `PATH` 中未安装这些工具，该测试会自动跳过（不计入失败）。
