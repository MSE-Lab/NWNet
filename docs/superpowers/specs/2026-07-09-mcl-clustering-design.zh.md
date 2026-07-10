# MCL 聚类设计

## 范围

本文档描述 NWNet 的第三阶段：基于第二阶段输出的优化蛋白相似性网络进行 MCL 聚类。

本阶段只负责产生聚类中间结果。最终 orthogroup 结果整理、完整蛋白 ID 还原、结果表格输出等内容作为第四阶段单独设计。

## 目标

- 支持全局 MCL：直接对第二阶段优化网络运行 MCL。
- 支持适应性 MCL：按 connected component 独立选择 MCL inflation。
- 对小 CC 进行跳过处理，避免过度拆分。
- 使用 Louvain 模块度判断 CC 是否结构松散、是否需要适应性 inflation。
- 使用基于无权密度的平方根指数下降模型计算适应性 inflation。
- 固定使用 `igraph` 执行 Louvain 社区检测。
- 并行执行多个 CC 的 MCL job，提高运行速度。
- 并行执行大 CC 的 Louvain 决策分析，并用进度条显示进度。
- 对适应性 MCL job 支持断点续接。

## 输入

主要输入来自第二阶段：

```text
output/network_optimization/optimized_network.tsv
```

字段：

```text
source_protein_index	target_protein_index	final_weight
0	892	0.623
```

该网络为加权无向蛋白相似性网络，节点为整数 `protein_index`。

辅助输入：

```text
output/mappings/proteins.tsv
```

该文件不在第三阶段用于最终结果还原，只用于必要的校验和指标统计。完整结果输出属于第四阶段。

## MCL 模式

第三阶段支持两类 MCL：

```text
--mcl-mode global
--mcl-mode adaptive
```

### Global MCL

Global MCL 直接将第二阶段优化网络交给 MCL 聚类。

默认 inflation：

```text
global_inflation = 1.2
```

用户可以手动修改：

```text
--inflation 1.5
```

Global MCL 不做断点续接，直接运行一次全图 MCL。

### Adaptive MCL

Adaptive MCL 先对优化网络划分 connected components，简称 CC，然后每个 CC 独立决定处理方式和 inflation。

核心思想：

- 小 CC 不运行 MCL，直接作为一个聚类单元传递给第四阶段。
- 大 CC 先用 Louvain 计算模块度。
- 模块度低的 CC 使用默认 inflation。
- 模块度高的 CC 使用基于密度公式计算出的适应性 inflation。
- 每个需要运行 MCL 的 CC 是一个独立 job。
- 多个 CC MCL job 并行执行。

当前实现中，小 CC 会直接生成 `skip_small_cc` 决策，不进入 Louvain 分析队列；屏幕上的大 CC 分析进度条只统计 `CC size >= min_cc_size_for_adaptive_mcl` 的 CC。

## CC 划分

Adaptive MCL 首先在 `optimized_network.tsv` 上划分无向 connected components。

为了避免对每个 CC 反复扫描全图，程序会先一次性建立每个 CC 的边列表：

```text
component_edge_lists(edges, components)
```

后续 density、Louvain 和 MCL 子图写出都复用该 CC 自己的边列表。

每个 CC 记录：

```text
cc_id
protein_count
edge_count
density
modularity
inflation
mcl_action
```

建议输出：

```text
output/mcl/metrics/adaptive_cc_metrics.tsv
```

## 小 CC 处理

默认小 CC 阈值：

```text
min_cc_size_for_adaptive_mcl = 10
```

规则：

- `CC size < 10` 的 CC 不运行 MCL。
- 小 CC 直接作为一个 cluster 单元写入第三阶段聚类中间结果。
- 小 CC 的 `mcl_action` 记录为 `skip_small_cc`。
- 该阈值允许用户调节。

## Louvain 模块度筛选

对于 `CC size >= 10` 的 CC，先运行 Louvain 社区检测，并计算模块度：

```text
Q = modularity(G_cc, louvain_communities, weight="weight")
```

Louvain 使用：

```text
igraph.Graph.community_multilevel(weights=...)
```

默认模块度阈值：

```text
modularity_threshold = 0.3
```

规则：

```text
if Q < modularity_threshold:
    inflation = 1.2
else:
    inflation = adaptive_inflation_by_density
```

只根据 `Q` 判断是否使用适应性 inflation，不额外要求 Louvain 社区数量至少为 2。

Louvain 检出的社区数量仍应记录到指标文件，便于后续分析。

## 自适应膨胀因子

适应性 inflation 采用基于无权图密度的平方根指数下降模型：

```text
I_base = I_max - (I_max - I_min) * sqrt(density)
```

默认参数：

```text
I_min = 1.2
I_max = 2.4
```

无权图密度：

```text
density = 2m / (n * (n - 1))
```

其中：

- `n` 是 CC 内节点数量。
- `m` 是 CC 内无向边数量。
- 不考虑边权。
- 如果 `n < 2`，density 记为 `0`。

最终 inflation：

```text
inflation = clamp(I_base, I_min, I_max)
```

建议将 inflation 保留两位小数，用于日志、指标和 MCL 调用。

效果：

- 高密度 CC：`sqrt(density)` 接近 1，inflation 接近 `I_min`，避免过度切分紧密家族。
- 低密度 CC：`sqrt(density)` 接近 0，inflation 接近 `I_max`，更强地切分松散连接。

示例：

```text
density = 1.00 -> inflation = 1.20
density = 0.25 -> inflation = 1.80
density = 0.04 -> inflation = 2.16
density = 0.00 -> inflation = 2.40
```

## Adaptive MCL 决策流程

```text
for each connected component CC:
    if CC size < min_cc_size_for_adaptive_mcl:
        output CC as one cluster
        mcl_action = skip_small_cc

    else:
        run Louvain on CC
        compute modularity Q

        if Q < modularity_threshold:
            inflation = global_inflation
            mcl_action = default_inflation
            run MCL on this CC

        else:
            density = 2m / (n * (n - 1))
            inflation = I_max - (I_max - I_min) * sqrt(density)
            inflation = clamp(inflation, I_min, I_max)
            mcl_action = adaptive_inflation
            run MCL on this CC
```

不同 CC 不合并运行 MCL。每个 CC 独立运行，保证每个 CC 可以使用自己的 inflation。

屏幕日志不逐行打印每个 CC 的 density、Q 和 action；这些详细信息写入 `adaptive_cc_metrics.tsv`。大 CC Louvain 决策和 adaptive MCL job 都使用进度条格式显示。

## 并行策略

Adaptive MCL 中，大 CC Louvain 决策和每个需要运行 MCL 的 CC job 都可以并行。

大 CC Louvain 决策：

```text
parallel_jobs = min(--cpus, large_cc_count)
```

小 CC 不进入该队列。

每个需要运行 MCL 的 CC 是一个独立 MCL job。

多个 CC MCL job 可以并行运行。

用户输入总 CPU 数：

```text
--cpus 32
```

第一版默认：

```text
threads_per_mcl_job = 1
parallel_mcl_jobs = min(cpus, pending_cc_jobs)
```

即 `--cpus` 控制最多同时运行多少个 CC MCL job。

如果后续确认 MCL 命令支持多线程，再扩展为每个 job 多线程调度。

## Adaptive MCL 断点续接

Global MCL 不需要断点续接。

Adaptive MCL 需要断点续接。

每个 CC MCL job 独立目录：

```text
output/mcl/adaptive_jobs/
  cc_00012/
    input_network.tsv
    params.json
    clusters.tsv
    status.json
```

`input_network.tsv` 是该 CC 的子网络，字段：

```text
source_protein_index	target_protein_index	weight
```

`params.json` 记录：

```json
{
  "cc_id": 12,
  "protein_count": 245,
  "edge_count": 1830,
  "density": 0.061,
  "modularity": 0.42,
  "inflation": 2.10,
  "mcl_action": "adaptive_inflation"
}
```

任务完成标准：

- `status.json` 存在
- `status.json.status == "done"`
- `clusters.tsv` 存在

支持：

- `--force` 强制重跑已完成 CC MCL job。
- 默认跳过满足完成标准的 CC MCL job。

## 输出

第三阶段输出聚类中间结果，不负责最终 orthogroup 表格。

建议输出目录：

```text
output/mcl/
  global/
    clusters.tsv
    mcl_params.json
  adaptive/
    clusters.tsv
    mcl_params.json
  adaptive_jobs/
    cc_00012/
      input_network.tsv
      params.json
      clusters.tsv
      status.json
  metrics/
    adaptive_cc_metrics.tsv
    mcl_metrics.json
```

`clusters.tsv` 建议使用整数 ID：

```text
cluster_id	protein_index
0	123
0	892
1	456
```

最终将 `protein_index` 还原为完整 `protein_id`，并生成 orthogroup 结果，属于第四阶段。

## MCL 调用约定

MCL 输入使用三列网络：

```text
source_protein_index	target_protein_index	weight
```

Global MCL 使用整个 `optimized_network.tsv`。

Adaptive MCL 对每个需要运行 MCL 的 CC 生成独立 `input_network.tsv`。

MCL inflation 参数由以下来源决定：

- Global MCL：用户指定值，默认 `1.2`。
- Adaptive MCL 小 CC：不运行 MCL。
- Adaptive MCL 低模块度 CC：`global_inflation`，默认 `1.2`。
- Adaptive MCL 高模块度 CC：密度公式计算出的 adaptive inflation。

## 指标

建议输出：

```text
output/mcl/metrics/mcl_metrics.json
```

建议记录：

- MCL 模式：`global` 或 `adaptive`
- 输入节点数
- 输入边数
- CC 数量
- 小 CC 跳过数量
- 运行默认 inflation 的 CC 数量
- 运行 adaptive inflation 的 CC 数量
- Louvain 模块度阈值
- `I_min`
- `I_max`
- 每个 CC 的 density、modularity、inflation、mcl_action
- 输出 cluster 数量
- cluster size 分布
- Adaptive MCL job 完成数量
- Adaptive MCL job 跳过数量
- Adaptive MCL job 失败数量

## 校验与错误处理

实现时应校验：

- 输入网络文件存在。
- 输入网络字段包含 `source_protein_index`、`target_protein_index`、`final_weight` 或等价权重字段。
- MCL 可执行程序可用，或给出清晰错误信息。
- Louvain 依赖可用，或给出清晰错误信息。
- `global_inflation > 0`。
- `I_min > 0`。
- `I_max >= I_min`。
- `min_cc_size_for_adaptive_mcl >= 1`。
- `modularity_threshold` 在合理范围内。
- `--cpus >= 1`。
- Adaptive MCL 已完成任务同时具备 `status.json` 和 `clusters.tsv`。

需要打印提醒的情况：

- 输入网络没有边。
- 所有 CC 都小于 `min_cc_size_for_adaptive_mcl`。
- 没有 CC 触发 adaptive inflation。
- Louvain 在某个 CC 上失败时，该 CC 使用默认 inflation 作为回退。
- 某个 CC 的 density 无法计算时，density 记为 `0`。
