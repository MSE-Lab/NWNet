# NWNet 项目文件结构总览

## 总体原则

NWNet 按一套完整流程运行：

```text
FASTA 输入
  -> 第一部分：初始序列相似性网络构建
  -> 第二部分：网络优化
  -> 第三部分：MCL / Adaptive MCL
  -> 第四部分：Orthogroup 结果输出
```

因此，用户侧调用是一条主流程命令：

```text
python -m nwnet run --input-dir <fasta_dir> --output-dir <output_dir>
```

代码侧仍按阶段拆分目录，便于维护；参数统一集中在一个文件中，避免每个模块各自维护一套参数。

## 当前顶层结构

```text
nwnet/
  __init__.py
  __main__.py
  cli.py
  parameters.py
  pipeline.py
  stage_runner.py

  core/
  alignment/
  initial_network/
  network_optimization/
  mcl/
  orthogroups/
```

说明：

- `cli.py`：命令行入口。
- `parameters.py`：全流程统一参数定义和 CLI 参数注册。
- `pipeline.py`：全流程调度，负责按顺序调用四个阶段。
- `stage_runner.py`：内部子进程入口，用于隔离 Stage 2 网络优化和 Stage 3 MCL 的峰值内存。
- `core/`：多阶段共享工具。
- `alignment/`：可复用比对模块。
- `initial_network/`：第一部分。
- `network_optimization/`：第二部分。
- 四个阶段目录均已建立。

## 通用模块

### core/

```text
nwnet/core/
  __init__.py
  models.py
  io_utils.py
  memory.py
  scheduler.py
  progress.py
  signatures.py
```

职责：

- 通用数据结构。
- JSON / TSV / 目录创建 / 原子替换等 IO 工具。
- 阶段间内存释放；在 Linux/glibc 环境下尝试 `malloc_trim(0)`。
- CPU 自动调度逻辑。
- 屏幕进度输出工具。
- 可复用缓存签名工具，用于参数、节点成员集合等稳定校验。

## 屏幕输出

程序运行时会在屏幕打印时间戳前缀的进度信息，便于远程运行时判断当前步骤和任务进展。

示例：

```text
[2026-07-10 21:35:12] Reading FASTA files from: /data/faa
```

同时，屏幕输出会追加保存到：

```text
output/nwnet.log
```

多任务比对和 adaptive MCL job 使用进度条格式显示；在交互式终端中会尽量单行刷新，重定向或后台运行时会按比例写入进度快照，避免日志过长。

主要输出包括：

- 总流程开始、预检查、四个阶段开始、总流程结束。
- 输入目录、输出目录、CPU 数、比对方法、MCL 模式。
- 第一部分读取到的 FASTA 文件数、基因组数、蛋白数、小世界网络参数 `k/p/seed`、连通性、聚类系数、基因组对比对任务进度。
- 第二部分初始边数、去重边数、基础网络边数、CC 数、代表序列数量、跨 CC all-to-all 任务进度、Jaccard 后边数。
- 第三部分 MCL 输入边数、CC 决策、adaptive MCL job 进度、最终 cluster 数。
- 第四部分基因组数、蛋白数、cluster 数、OG 数、未分配基因数、最终输出目录。
- 总流程结束时输出 preflight、四个阶段和 total 的耗时统计。

### alignment/

```text
nwnet/alignment/
  __init__.py
  base.py
  factory.py
  diamond.py
  blastp.py
  mmseqs.py
  hits.py
```

职责：

- 封装 DIAMOND、BLASTP、MMseqs2。
- 统一 hit 解析、coverage 计算、阈值过滤、weight 计算。
- 被第一部分和第二部分复用；后续如新增比对工具，只需新增独立后端文件并在 `factory.py` 注册。

## 第一部分：初始网络构建

```text
nwnet/initial_network/
  __init__.py
  pipeline.py
  fasta.py
  mapping.py
  small_world.py
  jobs.py
  makeup.py
```

职责：

- 解析按基因组组织的蛋白 FASTA。
- 兼容 `genome_id|local_protein_id` 与 UniProt `sp|...` / `tr|...` header；前者保留完整 `genome_id|local_protein_id`，后者使用 accession 作为 `protein_id`。
- 生成 `genomes.tsv`、`proteins.tsv`、`protein_sequences.faa`。
- 生成每个基因组的规范化 FASTA，供外部比对工具使用。
- 构建小世界基因组网络。
- 执行基因组对双向比对任务；小世界网络中的一条基因组连接会展开为两个有向 comparison job。
- 使用 DIAMOND 时缓存 genome-level subject 数据库，减少双向比对中的重复建库开销。
- 支持断点续接；复用 `hits.tsv` 前会校验 `status.json`、有向基因组对、比对方法以及过滤/权重参数，避免参数变化后误用旧结果。
- 支持孤立基因回补比对机制（`makeup.py`）：对未获得比对命中的孤立蛋白，全库单次检索补齐同源边。
- 合并已完成 hits 时流式写入 `initial_protein_network.tsv`，不再构造完整 `merged_hits` 列表。
- 输出 `initial_protein_network.tsv`。

输出结构：

```text
output/
  intermediates/
    mappings/
      genomes.tsv
      proteins.tsv
      protein_sequences.faa
      genome_fastas/
        0.faa
    genome_network/
      genome_edges.tsv
      genome_network_metrics.json
    alignments/
      databases/
        diamond/
          genome_0.dmnd
      <genome_i>__<genome_j>/
        hits.tsv
        status.json
    manifests/
      comparison_jobs.tsv
    initial_network/
      initial_protein_network.tsv
```

## 第二部分：网络优化

```text
nwnet/network_optimization/
  __init__.py
  pipeline.py
  graph_io.py
  base_filters.py
  graph_utils.py
  representatives.py
  sequences.py
  meta_graph.py
  jobs.py
```

职责：

- 读取第一部分的初始网络。
- 保留第一部分有向 hit 方向，用于真实 RBH 判断。
- 执行 `RBH / cutoff / GBR`，筛选后合并为无向基础网络。
- `RBH / GBR` 筛选时直接记录无向边最大权重，避免保留完整 retained 中间边表。
- 划分 connected components。
- 选择代表序列。
- 使用代表序列补边。
- 构建 CC meta-graph。
- 仅对代表序列直接连接支持的 CC pair 执行跨 CC all-to-all 补边。
- 缓存参与补边的 CC FASTA；使用 DIAMOND 时缓存并复用 CC 数据库，且可在 FASTA 更新、CC 成员集合变化或数据库损坏时自动重建。
- 跨 CC pair 任务复用前会校验左右 CC 成员签名、比对方法以及过滤/权重参数，避免补边阶段复用错误缓存。
- 使用 Jaccard 修饰边权。
- 输出 `optimized_network.tsv`。

输出结构：

```text
output/intermediates/network_optimization/
  base_network.tsv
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
    cc_12.faa.status.json
  cc_databases/
    diamond/
      cc_45.dmnd
      cc_45.dmnd.status.json
  _stage_runner/
  metrics/
    connected_components.tsv
    meta_components.tsv
    network_optimization_metrics.json
```

## 第三部分：MCL / Adaptive MCL

```text
nwnet/mcl/
  __init__.py
  pipeline.py
  graph_io.py
  mcl_runner.py
  adaptive.py
  louvain.py
  refinement.py
  jobs.py
```

职责：

- 读取第二部分 `optimized_network.tsv`。
- 支持 global MCL。
- 支持 adaptive MCL。
- 对 CC 划分并按规则决定 inflation。
- 使用进度条显示 CC 决策分析，详细 CC 指标写入 `adaptive_cc_metrics.tsv`。
- 小 CC 直接作为 cluster。
- 大 CC 使用 igraph Louvain 计算 modularity。
- 根据平均拷贝倍率与 modularity 计算 adaptive inflation。
- 支持 Post-MCL 事后校验机制（`refinement.py`）：对 CC 拆分后的子簇按相对拓扑连接度与基因组存在谱进行双重回验与回滚合并（Merge-Back）。
- 并行运行 CC-level MCL job，并向外部 MCL 传递 `-te <threads>`。
- 支持 adaptive MCL 断点续接。

第三部分固定依赖：

```text
igraph>=0.11
```

输出：

```text
output/intermediates/mcl/
  global/
    input_network.tsv
    clusters.tsv
    mcl_params.json
  adaptive/
    clusters.tsv
    mcl_params.json
    post_mcl_merges.tsv
  adaptive_cc_edges/
    cc_00012.abc
  adaptive_jobs/
    cc_00012/
      params.json
      clusters.tsv
      status.json
  _stage_runner/
  metrics/
    adaptive_cc_metrics.tsv
    mcl_metrics.json
```

## 第四部分：结果输出

```text
nwnet/orthogroups/
  __init__.py
  pipeline.py
  loader.py
  writer.py
  summary.py
  rescue.py
  benchmark.py
```

职责：

- 读取第三部分 `clusters.tsv`。
- 使用 `proteins.tsv` 和 `genomes.tsv` 将整数 ID 转回完整蛋白 ID。
- 执行 SoftCore 靶向代表序列挽救（`rescue.py`）：对近核心单拷贝候选簇针对性召回缺失基因组中的 Unassigned 孤立基因与碎片簇。
- 按 OG 大小从大到小编号。
- 参考 OrthoFinder 习惯，主 Orthogroups 只保留多基因簇；单基因 cluster 与没有进入任何多基因簇的蛋白统一写入 `UnassignedGenes.txt`。
- Summary、single-copy 和 gene count 矩阵只基于主 Orthogroups 统计。
- 输出 orthogroup、summary、single-copy、unassigned genes、gene count 矩阵以及 `SoftCore_Rescued.tsv`。
- 可选输出 benchmark pairwise TSV。

输出：

```text
Orthogroups/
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

## 文档组织

总结构说明：

```text
docs/reports/project-file-structure.zh.md
```

阶段实现报告：

```text
docs/reports/stage1-initial-network-implementation.zh.md
docs/reports/stage2-network-optimization-implementation.zh.md
docs/reports/stage3-mcl-implementation.zh.md
docs/reports/stage4-orthogroup-output-implementation.zh.md
```

每个阶段报告中保留当前阶段需要关注的局部文件结构；本文件保留四个部分的总体结构。
