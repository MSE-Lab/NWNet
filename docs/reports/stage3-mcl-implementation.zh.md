# 第三部分实现报告：MCL / Adaptive MCL

## 当前调用方式

第三部分已经接入总流程：

```text
python -m nwnet run --input-dir <fasta_dir> --output-dir <output_dir>
```

内部连接关系：

```text
output/intermediates/network_optimization/optimized_network.tsv
        |
        v
output/intermediates/mcl/adaptive/clusters.tsv
```

默认 MCL 模式为：

```text
--mcl-mode adaptive
```

也可以选择：

```text
--mcl-mode global
```

## 第三部分功能

第三部分完成以下工作：

1. 使用第二部分生成的 `optimized_network.tsv`。
2. 支持 global MCL：全图一次性运行 MCL。
3. 支持 adaptive MCL：按 connected component 分别决定是否运行 MCL 和使用什么 inflation。
4. 小 CC 直接作为一个 cluster 输出。
5. 大 CC 使用 igraph Louvain 模块度分析。
6. 根据模块度和密度决定 adaptive inflation。
7. adaptive MCL job 支持断点续接。
8. 外部 MCL 调用支持 `-te <threads>` 多线程。
9. 输出整数 ID 聚类结果，供第四部分 orthogroup 输出使用。

第三部分固定使用 `igraph` 执行 Louvain 社区检测：

```text
igraph.Graph.community_multilevel(weights=...)
```

项目依赖中已声明：

```text
igraph>=0.11
```

## 屏幕输出

第三部分运行时会打印关键进度信息，包括：

- global 模式下，从 `optimized_network.tsv` 流式写出的 MCL abc 输入文件路径。
- adaptive 模式下，流式扫描的 `optimized_network.tsv` 路径。
- MCL 输入边数和 MCL 模式。
- Global MCL 的线程数、inflation、cluster 数和输出路径。
- Adaptive MCL 的 connected component 数量和小 CC 阈值。
- 大 CC Louvain 决策分析进度条，例如 `[2026-07-10 21:35:12] Adaptive large CC analysis: [##########--------------------] 1000/4809 ( 20.8%)`。
- CC 决策汇总数量：`skip_small / default_inflation / adaptive_inflation`。
- adaptive MCL 需要外部 MCL 的任务数、待运行任务数和 CPU 布局。
- adaptive MCL job 进度条，例如 `[2026-07-10 21:35:12] Adaptive MCL: [#####-------------------------] 5/30 ( 16.7%)`。
- 最终输出 cluster 数和 `clusters.tsv` 路径。

以上屏幕输出会同步追加保存到总输出目录下的 `nwnet.log`。

## 输入文件

```text
output/intermediates/network_optimization/optimized_network.tsv
```

字段：

```text
source_protein_index	target_protein_index	final_weight
```

## Global MCL

Global MCL 会直接对整个优化网络运行外部 `mcl`：

```text
mcl input_network.tsv --abc -I <inflation> -o mcl_output.txt
```

global 模式不会先把完整 `optimized_network.tsv` 读成 Python `MclEdge` 列表，而是流式写出 MCL abc 输入：

```text
output/intermediates/mcl/global/input_network.tsv
```

随后直接把这个 abc 文件传给外部 `mcl`。这样可以避免 global MCL 阶段额外常驻一份完整优化网络边表。

Global MCL 写出 clusters 和 metrics 后会显式释放 cluster 列表，并调用统一内存释放函数。

实际命令会使用 MCL 自带线程参数：

```text
mcl input_network.tsv --abc -I <inflation> -te <threads> -o mcl_output.txt
```

Global MCL 中：

```text
threads = --cpus
```

默认 inflation：

```text
--inflation 1.2
```

输出：

```text
output/intermediates/mcl/global/clusters.tsv
output/intermediates/mcl/global/mcl_params.json
```

## Adaptive MCL

Adaptive MCL 默认启用。

规则：

```text
CC size < 10
```

的小 CC 不运行 MCL，直接作为一个 cluster。

程序会先把所有 CC 分成两类：

```text
small CC: size < --min-cc-size-for-adaptive-mcl
large CC: size >= --min-cc-size-for-adaptive-mcl
```

小 CC 会直接生成 `skip_small_cc` 决策，不进入 Louvain 分析队列。因此屏幕上的 `Adaptive large CC analysis` 进度条总数只统计大 CC 数量，而不是全部 CC 数量。

Adaptive MCL 不再一次性把完整 `optimized_network.tsv` 读入 Python。当前实现采用两遍流式处理：第一遍用 Union-Find 划分 connected components 并统计输入边数，第二遍只把需要 Louvain/MCL 的大 CC 边写入独立 `.abc` 分片文件；小 CC 直接作为一个 cluster 输出。

大 CC 会先计算：

- 无权 density
- igraph Louvain 模块度 Q
- Louvain community 数量

如果：

```text
Q < 0.3
```

使用默认 inflation：

```text
1.2
```

否则使用 adaptive inflation。

大 CC 的边分片保存在：

```text
output/intermediates/mcl/adaptive_cc_edges/cc_<cc_id>.abc
```

Louvain 决策时只读取当前 CC 的 `.abc` 分片；真正运行外部 MCL 时会直接把该 `.abc` 文件交给 `mcl --abc`，不再为了运行 MCL 把该 CC 的边重新读回 Python。这样 adaptive 模式的常驻内存主要来自 CC 节点集合、节点到 CC 的映射、决策和最终 clusters，而不是完整优化网络边表。

大 CC 的 Louvain 决策会按 `--cpus` 并行执行：

```text
parallel_jobs = min(--cpus, large_cc_count)
```

如果 `--cpus` 小于 1，则至少使用 1 个 worker。

需要外部 MCL 的 adaptive CC job 会使用 CPU 自动调度：

```text
parallel_jobs * threads_per_job <= --cpus
```

例如：

```text
--cpus 16, pending MCL jobs = 4  ->  parallel_jobs=4, threads_per_job=4
--cpus 16, pending MCL jobs = 1  ->  parallel_jobs=1, threads_per_job=16
```

每个外部 MCL job 都会以：

```text
mcl ... -te <threads_per_job>
```

运行。屏幕日志会输出：

```text
Adaptive MCL CPU layout: parallel_jobs=<n>, threads_per_job=<t>, used_cpus=<n*t>
```

### Adaptive MCL 断点续接校验

每个 adaptive MCL job 仍然保存在：

```text
output/intermediates/mcl/adaptive_jobs/cc_<cc_id>/
```

但复用缓存时不只检查 `status.json` 是否为 `done`，还会检查：

```text
cc_id
node_signature
edge_signature
parameters
clusters.tsv 是否存在
```

其中：
- `node_signature` 表示当前 CC 的 protein index 集合。
- `edge_signature` 表示当前 CC 内部边及边权。
- `parameters` 包含本次 MCL 可影响结果的参数，例如 `mcl_executable`、`inflation`、`mcl_action`、`min_cc_size_for_adaptive_mcl`、`modularity_threshold`、`inflation_min` 和 `inflation_max`。

如果旧缓存来自不同网络、不同 CC 节点集合、不同边权或不同 MCL 参数，即使目录名仍然是同一个 `cc_id`，也会被判定为过期并重新运行该 job。这可以避免旧的 `clusters.tsv` 被混入当前结果，导致同一个 protein index 出现在多个 cluster 中。

## Adaptive Inflation 决策机制

在 Adaptive MCL 中，为了兼顾核心单拷贝家族的完整性与多拷贝扩张家族的解析度，采用 **Louvain 模块度门禁 + 基因组平均拷贝倍率（Copy-Number Ratio, $\bar{C}$）** 协同驱动的自适应模型：

1. **结构门禁**：仅在 Louvain 社区检测发现显著子群结构（$Q \ge \text{modularity\_threshold}$，默认 0.2）时触发自适应调节；若 $Q < \text{modularity\_threshold}$，直接使用保守默认 Inflation（1.20）。
2. **力度调节**：设连通块包含 $|V|$ 个蛋白，覆盖 $N_{\text{cov}}$ 个基因组，计算平均拷贝数 $\bar{C} = \frac{|V|}{N_{\text{cov}}}$：
   $$I(\bar{C}) = I_{\min} + (I_{\max} - I_{\min}) \times \min\left(1.0, \max\left(0.0, \frac{\bar{C} - 1.0}{C_{\text{threshold}} - 1.0}\right)\right)$$
   - 当 $\bar{C} \le 1.0$（纯单拷贝主导）：输出最低基线 $I_{\min} = 1.20$，温和保护不拆散；
   - 当 $\bar{C} \ge C_{\text{threshold}}$（默认 2.0，多拷贝扩张）：输出最高 $I_{\max} = 1.50$，强化切分分离旁系同源亚群；
   - 当 $1.0 < \bar{C} < 2.0$：在 $[I_{\min}, I_{\max}]$ 之间线性插值。

## Post-MCL 事后拓扑与基因组分布校验机制（Refinement & Merge-Back）

为了彻底消除 MCL 算法在局部瓶颈处机械切割导致的同源群过度碎裂（Over-split）问题，Stage 3 在各个 CC 完成聚类后引入了**事后校验与合并机制**（`--post-mcl-refinement`）：

### 1. 机制设计背景
MCL（Markov Cluster Algorithm）基于随机游走与概率转移矩阵的展开和膨胀，在图拓扑上遇到由于基因组组装质量、测序截短或序列局部变异造成的“弱瓶颈连接”时，容易进行机械式切割。在同源群推断中，**过度切分（Over-split）的代价是非对称的**——它会导致同源关系在聚类阶段永久丢失且下游无法自愈。因此，在 CC 拆分后引入事后拓扑与系统发育存在谱校验，作为防止过度切分的最后一道安全屏障。

### 2. 判定准则与数学模型
对于任意单个连通块拆分出的子簇集合 $\{C_1, C_2, \dots, C_k\}$，系统评估任意具有跨簇连接的子簇对 $(C_i, C_j)$：

1. **几何平均相对拓扑连接度（Relative Topological Connectivity）**：
   - 定义跨簇边权重之和为 $W_{\text{inter}}(C_i, C_j) = \sum_{u \in C_i, v \in C_j} w(u, v)$；
   - 定义各自簇内边权重之和为 $W_{\text{intra}}(C_i) = \sum_{u, v \in C_i} w(u, v)$，以及 $W_{\text{intra}}(C_j)$；
   - 计算相对连接强度：
     $$\text{Connectivity}(C_i, C_j) = \frac{W_{\text{inter}}(C_i, C_j)}{\sqrt{\max(W_{\text{intra}}(C_i), \epsilon) \times \max(W_{\text{intra}}(C_j), \epsilon)}}$$
   - **判定准则**：若 $\text{Connectivity}(C_i, C_j) \ge \text{post\_mcl\_min\_connectivity}$（默认 0.50），说明两子簇间的互连密度与簇内密度处于同一量级，判定为机械切分瓶颈，触发合并（Merge-Back）。

2. **基因组存在谱（Phyletic Profile Jaccard Index）协同校验**：
   - 提取两子簇分别覆盖的基因组 ID 集合 $G(C_i)$ 与 $G(C_j)$；
   - 计算物种分布 Jaccard 相似度：
     $$J_{\text{genome}}(C_i, C_j) = \frac{|G(C_i) \cap G(C_j)|}{|G(C_i) \cup G(C_j)|}$$
   - **判定准则**：若两子簇在物种存在性上高度重叠（$J_{\text{genome}} \ge \text{post\_mcl\_min\_genome\_jaccard}$，默认 0.80），且跨簇连接度达到回退门槛（$\text{Connectivity} \ge 0.5 \times \text{post\_mcl\_min\_connectivity} = 0.25$），判定为同一核心家族被误切，执行合并。

3. **并查集全局重构与审计**：
   - 使用 Union-Find 数据结构对所有触发合并的子簇对执行 `union(i, j)`，完成多子簇的传递闭包合并。
   - 合并完成后按大小和最小节点索引重新排序。
   - 所有合并事件记录写入 `intermediates/mcl/adaptive/post_mcl_merges.tsv`。

### 3. 输出文件与字段说明

`intermediates/mcl/adaptive/post_mcl_merges.tsv` 字段：
- `cc_id`：所属连通块 ID
- `cluster_a`, `cluster_b`：被合并的两个子簇原始索引
- `size_a`, `size_b`：两子簇的蛋白序列数量
- `connectivity`：实测相对拓扑连接度
- `genome_jaccard`：实测基因组存在谱 Jaccard 相似度
- `reason`：触发合并的具体规则原因（如 `high_connectivity` 或 `genome_overlap_connectivity`）

默认参数：

```text
I_min = 1.2
I_max = 1.5
modularity_threshold = 0.2
copy_ratio_threshold = 2.0
post_mcl_refinement = True
post_mcl_min_connectivity = 0.5
post_mcl_min_genome_jaccard = 0.8
```

示例：

```text
density = 1.00 -> inflation = 1.20
density = 0.25 -> inflation = 1.80
density = 0.04 -> inflation = 2.16
density = 0.00 -> inflation = 2.40
```

## 输出文件

```text
output/intermediates/mcl/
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
    mcl_request.json
    mcl_summary.json
  global/
    input_network.tsv
    clusters.tsv
    mcl_params.json
  metrics/
    adaptive_cc_metrics.tsv
    mcl_metrics.json
```

`clusters.tsv` 字段：

```text
cluster_id	protein_index
```

每个 CC 的详细拓扑指标仍然保存在：

```text
output/intermediates/mcl/metrics/adaptive_cc_metrics.tsv
```

屏幕不再逐行打印每个 CC 的 density、Q 和 action，避免大数据集时日志过长。

## 文件结构

四个部分的总文件结构单独保存在：

```text
docs/reports/project-file-structure.zh.md
```

本节只列出第三部分需要关注的局部结构：

```text
nwnet/
  parameters.py          全流程统一参数定义
  pipeline.py            总流程调度，第三部分由这里调用

  mcl/
    __init__.py
    pipeline.py          第三部分主流程
    graph_io.py          optimized_network 与 clusters 读写
    louvain.py           CC、density、igraph Louvain 和模块度
    adaptive.py          adaptive inflation 决策
    refinement.py        Post-MCL 拓扑连接与基因组存在谱校验
    mcl_runner.py        外部 MCL 调用与输出解析
    jobs.py              adaptive MCL job 状态
```

## 当前参数

第三部分参数仍然来自统一参数文件：

```text
nwnet/parameters.py
```

相关参数：

```text
--mcl-mode
--mcl-executable
--inflation
--min-cc-size-for-adaptive-mcl
--modularity-threshold
--inflation-min
--inflation-max
--cpus
--force
```

## 工具检查

程序会在总流程开始的 preflight 阶段检查本次运行实际会用到的工具：

- `--align-method diamond` 时检查 DIAMOND。
- `--align-method blastp` 时检查 BLASTP / makeblastdb。
- `--align-method mmseqs2` 时检查 MMseqs2。
- 无论 `--mcl-mode global` 还是 `--mcl-mode adaptive`，都会在流程开始前检查 MCL。
- `--mcl-mode adaptive` 仍会在存在大 CC 时检查 Python 依赖 `igraph`。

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

第三部分新增测试覆盖：

- adaptive inflation 的平方根密度模型。
- 无权 density 计算。
- igraph Louvain 模块度可识别松散双模块结构。
- 小 CC 跳过 MCL 并直接输出 cluster。
- adaptive pipeline 可在不调用外部 MCL 的情况下输出小 CC clusters。
- MCL runner 会向外部 `mcl` 命令传递 `-te <threads>`。
- Global MCL 会使用 `--cpus` 作为 MCL 线程数。
- Global MCL 会流式写出 abc 输入文件，不把完整优化网络读成 Python 边列表。
