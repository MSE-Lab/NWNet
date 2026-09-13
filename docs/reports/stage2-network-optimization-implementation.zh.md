# 第二部分实现报告：网络优化

## 当前调用方式

第二部分现在不要求用户单独传入第一部分的各个输出路径。总流程会自动连接：

```text
python -m nwnet run --input-dir <fasta_dir> --output-dir <output_dir>
```

内部连接关系为：

```text
output/intermediates/initial_network/initial_protein_network.tsv
output/intermediates/mappings/proteins.tsv
output/intermediates/mappings/protein_sequences.faa
        |
        v
output/intermediates/network_optimization/base_network.tsv
        |
        v
output/intermediates/network_optimization/optimized_network.tsv
```

## 第二部分功能

第二部分完成以下工作：

1. 读取第一部分生成的初始蛋白相似性网络。
2. 保留第一部分的有向 hit 方向，用于真实 RBH 判断。
3. 按 `RBH / cutoff / GBR`（含 GBR_MAD 鲁棒统计回退）生成基础网络，并在筛选后合并为无向网络。
4. 划分 connected components。
5. 跳过过小 CC，并按 weighted degree 分层挑选代表序列。
6. 使用代表序列做跨 CC 补边，并应用跨 CC 权重折扣（`--cross-cc-weight-discount`）。
7. 构建 CC meta-graph。
8. 跳过最大的若干 meta-components，对代表序列直接连接支持的 CC pair 做 all-to-all 补边。
9. 使用 2-hop Jaccard 回退对最终边权进行结构修饰。
10. 输出第三部分 MCL 使用的优化网络。

## 性能与内存重点

第二部分在大规模数据上最容易慢的地方主要有三个：

1. `RBH / GBR` 过滤时对海量边反复访问蛋白元数据。
2. connected components 与 Jaccard 计算中的邻接结构构造。
3. 跨 CC all-to-all 任务中对蛋白索引到基因组索引的重复映射。

当前实现已经做了几处直接优化和内存优化：

- 在 `RBH / GBR` 过滤前先构造 `protein_index -> genome_index` 映射，避免在边循环里反复读取对象属性。
- `initial_protein_network.tsv` 采用多遍流式扫描：统计边数、RBH/GBR best-hit 建索引和最终筛选都从文件迭代读取，不再先构造完整 `initial_edges` 大列表。
- 不再使用会自动创建空集合的默认字典来记录 best hit，减少无效对象分配。
- connected components 默认使用 Union-Find，不再为 CC 划分构造完整邻接集合；Jaccard 按最终无向网络的 connected component 分块计算，每次只为一个 CC 构造排序邻接表。
- 跨 CC all-to-all 只构造一次 `genome_index` 映射，传给所有任务复用。
- 大量出现的边、hit、蛋白、MCL edge 等记录对象使用 `slots`，减少每个 Python 对象的额外字典开销。
- RBH / cutoff / GBR 过滤后的基础边表会转为轻量 `WeightedEdge(source, target, weight)`，不再携带后续优化不使用的 identity、coverage、evalue、bitscore。
- `RBH / GBR` 在判断保留边时直接维护无向边最大权重表，不再先构造完整 retained 边列表再二次去重，避免在基础网络筛选末尾形成一份额外的大边表。
- `RBH / GBR` 的 best-hit 索引和无向边去重索引使用 packed integer key，不再使用 `(source, target)` 元组作为字典键；这不改变筛选结果，只减少高频 key 对象的内存占用。
- `cutoff` 网络方法直接用生成器传给无向去重，不再先构造一份过滤后的临时列表。
- `deduplicated_edge_count` 是纯统计指标，不影响网络构建结果；当前已移除该统计，避免为了一个指标额外维护大规模无向边集合。
- 基础网络筛选后先写出 `base_network.tsv` 检查点，后续步骤再按需读取该文件；因此 Stage 2 不再通过函数返回值长期持有基础网络大列表。
- `base_edges`、`representative_edges`、`cc_pair_edges` 等大对象在不再需要后立即释放。
- Jaccard 更新在同一边表中逐条替换，并按 CC 分块释放临时邻接结构，不再额外生成第二份完整 `optimized_edges` 副本。
- 写出 `optimized_network.tsv` 和 MCL 输入网络时使用原地排序，避免 `sorted(...)` 产生完整列表副本。
- MCL cluster 输出按行写入，不再先构造完整 `rows` 列表。
- 大对象删除后会调用统一的 `release_memory()`；该函数会先执行 Python GC，并在 Linux/glibc 环境下尝试 `malloc_trim(0)`，促使已释放的堆内存尽快归还给操作系统。

这些优化不改变输出结果，只减少 Python 层重复计算和峰值内存。

最终输出：

```text
output/intermediates/network_optimization/optimized_network.tsv
```

字段：

```text
source_protein_index	target_protein_index	final_weight
```

## 屏幕输出

第二部分运行时会打印关键进度信息，包括：

- 读取的 `proteins.tsv` 和初始网络路径。
- 蛋白记录数和初始有向边数。
- 基础网络处理方法：`RBH / cutoff / GBR`。
- 基础网络边数和 connected component 数量。
- CC 划分细分耗时：Union-Find connected components、CC edge counts、connected component metrics 写出。
- 选出的代表序列数量，是否执行代表序列比对。
- 代表序列跨 CC 补边数量。
- meta-component 数量、被跳过的 meta-component 数量。
- 跨 CC all-to-all 任务总数、待运行任务数、CPU 自动调度结果。
- 跨 CC all-to-all 进度条，例如 `[2026-07-10 21:35:12] Cross-CC all-to-all: [######------------------------] 10/50 ( 20.0%)`。
- Jaccard 更新后的优化网络边数和输出路径。

以上屏幕输出会同步追加保存到总输出目录下的 `nwnet.log`。

## 网络处理方法

基础网络方法：

```text
--network-method rbh
--network-method cutoff
--network-method GBR
```

默认：

```text
rbh
```

RBH 规则：

- 每个蛋白对每个目标基因组分别找 best hit。
- 并列最高 `weight` 的 hits 全部保留。
- 只有 `A -> B` 和 `B -> A` 两个真实方向都在对方 best hit 集合中时保留该边。
- RBH 判断完成后，保留边会合并为无向边；如果两个方向权重不同，保留最大权重。

GBR：

1. 先按每个蛋白到每个目标基因组的 best hit 判断真实双向 RBH。
2. 对每个 query 蛋白，统计它所有 RBH hit 中最低的 `weight`，作为该蛋白自己的动态阈值。
3. 如果某个蛋白没有任何 RBH，默认启用 **MAD（Median Absolute Deviation）鲁棒统计量回退**：计算该蛋白所有出边权重的局部中位数与绝对中位差，自适应设定动态阈值；当出边样本不足时回退至最高权重加微小值。这避免了无 RBH 蛋白被一刀切清零。
4. 保留该 query 蛋白所有 `weight >= query_threshold` 的有向边。
5. 最后合并为无向边，重复边保留最大权重。

跨连通块补边折扣（`--cross-cc-weight-discount`）：
- 跨 CC 补充边（代表序列比对及 CC-pair all-to-all 补边）引入的权重统一乘以折扣系数（默认 `0.01`），精确压制远缘旁系同源弱连接对同源簇内部拓扑的拉扯，防止 Core OG 被过度拆分。

2-hop Jaccard 结构修饰：
- 对叶子节点（度数 $\le 1$）引入 2 跳邻居回退（邻居的邻居），修复了低度数节点无法获得共享邻居拓扑加权的盲区，有效降低边缘蛋白被误并入无关大簇的风险。

## 代表序列与补边

## Connected Components 划分

基础网络的 connected components 默认使用 Union-Find 完成：

```text
scan edges -> union endpoints -> collect roots -> sort components
```

时间复杂度接近：

```text
O(V + E)
```

其中 `V` 是蛋白节点数，`E` 是基础网络边数。

旧 BFS 实现会构造完整邻接表，内存占用高于 Union-Find。之前较慢的主要原因不是 BFS 遍历本身，而是 CC 边数统计曾经对每个 CC 都重新扫描全部边，复杂度接近：

```text
O(CC_count * E)
```

现在已经改为：

```text
建立 protein_index -> cc_id 映射
只遍历一次边表统计每个 CC 的 edge_count
```

因此 CC 边数统计变为接近：

```text
O(V + E)
```

屏幕日志会分别输出：

```text
Union-Find connected components found: <count> in <time>
CC edge counts computed in <time>
Wrote connected component metrics in <time>
```

默认跳过：

```text
CC size < 5
```

每个 CC 的代表序列数量：

```text
ceil(sqrt(CC_size))
```

并限制在：

```text
1 到 5
```

代表序列来自第一部分保留的：

```text
output/intermediates/mappings/protein_sequences.faa
```

代表序列 FASTA header：

```text
>protein_index|protein_id
```

代表序列补边与跨 CC all-to-all 都复用统一比对模块：

```text
nwnet/alignment/
```

跨 CC all-to-all 的任务生成规则已经改为 direct 模式：

```text
只对代表序列比对中已经直接连接的 CC pair 进行 all-to-all
```

不再对同一个 meta-component 内所有 CC 两两展开，因此可以显著减少 CC-pair 任务数。

跨 CC all-to-all 的 CPU 调度固定为：

```text
threads_per_job = 1
parallel_jobs = min(--cpus, pending_job_count)
```

这样每个蛋白比对任务只占 1 核，通过增加并行任务数利用总 CPU。

为了减少重复 IO 和建库开销，第二部分会缓存：

```text
output/intermediates/network_optimization/cc_fastas/
output/intermediates/network_optimization/cc_databases/diamond/
```

- `cc_fastas/`：每个参与补边的 CC 只提取并写出一次 FASTA。
- `cc_databases/diamond/`：使用 DIAMOND 时，每个作为 subject 的 CC 只建一次数据库，并被多个 CC-pair job 复用；如果 FASTA 更新或 DIAMOND 报告数据库损坏，程序会删除旧库并自动重建。
- `cc_fastas/` 会同时写出状态文件，记录该 CC 的成员签名；如果同一个 `cc_id` 在新参数下对应的蛋白集合发生变化，旧 FASTA 不会被复用。
- `cc_databases/diamond/` 也会记录 subject CC 的成员签名；签名不一致时会重建数据库。
- `cc_pair_alignments/*/status.json` 会记录左右 CC 成员签名以及 `align_method`、`min_identity`、`min_coverage`、`max_evalue`、`weighting`；任一项不一致时，该 CC-pair job 会重新运行。

## Jaccard 权重优化

公式：

```text
jaccard(u,v) = |N(u) ∩ N(v)| / |N(u) ∪ N(v)|
final_weight = base_weight * (1 + jaccard)
```

不进行归一化，因此 `final_weight` 可以大于 1。

### Jaccard 候选实现测试

默认流程使用按 connected component 分块的排序邻接表实现：

```text
jaccard_update_by_connected_component
```

该实现会先在最终无向网络上划分 CC。由于不同 CC 之间没有边，某条边两端节点的邻居也只可能落在同一个 CC 内，因此分块计算不会改变 Jaccard 值。分块后每次只为一个 CC 构造邻接表，降低全局邻接结构带来的峰值内存。

保留的对照实现包括：

```text
jaccard_update
jaccard_update_sorted_adjacency
```

单元测试会比较分块实现与原始全局实现的输出权重是否一致。

本地 benchmark 命令：

```bash
python benchmarks/benchmark_jaccard.py --cases 1000:5000 3000:20000 8000:60000 12000:120000
```

真实网络 benchmark 命令：

```bash
python benchmarks/benchmark_jaccard.py --network output/intermediates/network_optimization/optimized_network.tsv
```

如果真实网络太大，可以先抽样：

```bash
python benchmarks/benchmark_jaccard.py --network output/intermediates/network_optimization/optimized_network.tsv --max-edges 1000000
```

当前本地合成网络初步结果：

```text
1000 nodes / 5000 edges:
  set_adjacency     0.036s, peak 1.113 MB
  sorted_adjacency  0.030s, peak 0.574 MB

3000 nodes / 20000 edges:
  set_adjacency     0.163s, peak 4.112 MB
  sorted_adjacency  0.125s, peak 2.213 MB

8000 nodes / 60000 edges:
  set_adjacency     0.488s, peak 12.506 MB
  sorted_adjacency  0.512s, peak 6.414 MB

12000 nodes / 120000 edges:
  set_adjacency     1.025s, peak 28.909 MB
  sorted_adjacency  1.213s, peak 12.513 MB
```

初步判断：排序邻接表实现可以明显降低 Jaccard 阶段 Python 峰值内存，但在较大稀疏随机图上可能比当前 `set` 实现慢。因此该方法暂时只作为候选实现和 benchmark 对象，不默认启用。

## Connected Components 默认实现

默认流程使用 Union-Find 实现：

```text
connected_components
```

旧 BFS 实现保留为 benchmark 对照：

```text
connected_components_bfs
```

Union-Find 版本只维护 `parent` 和 `size` 字典，不构造 `dict[int, set[int]]` 完整邻接表。单元测试要求默认 Union-Find 与旧 BFS 版本输出完全一致，包括 CC 排序规则：

```text
先按 size 从大到小，再按最小 protein_index 从小到大
```

本地 benchmark 命令：

```bash
python benchmarks/benchmark_connected_components.py --cases 1000:5000 3000:20000 8000:60000 12000:120000
```

真实网络 benchmark 命令：

```bash
python benchmarks/benchmark_connected_components.py --network output/intermediates/network_optimization/optimized_network.tsv
```

如果真实网络太大，可以先抽样：

```bash
python benchmarks/benchmark_connected_components.py --network output/intermediates/network_optimization/optimized_network.tsv --max-edges 1000000
```

当前本地合成网络初步结果：

```text
1000 nodes / 5000 edges:
  bfs_adjacency  0.005s, peak 0.799 MB
  union_find     0.003s, peak 0.110 MB

3000 nodes / 20000 edges:
  bfs_adjacency  0.022s, peak 2.865 MB
  union_find     0.011s, peak 0.438 MB

8000 nodes / 60000 edges:
  bfs_adjacency  0.079s, peak 8.817 MB
  union_find     0.035s, peak 1.188 MB

12000 nodes / 120000 edges:
  bfs_adjacency  0.181s, peak 20.936 MB
  union_find     0.080s, peak 1.751 MB
```

真实数据测试中，Union-Find 与旧 BFS 的 `components` 和 `result_hash` 完全一致，速度略快，Python 层峰值内存从 44.392 MB 降至 8.929 MB。因此当前版本已将默认 CC 划分切换为 Union-Find。

## 第二部分输出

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
  cc_databases/
    diamond/
      cc_45.dmnd
  _stage_runner/
    network_optimization_request.json
    network_optimization_summary.json
  metrics/
    connected_components.tsv
    meta_components.tsv
    network_optimization_metrics.json
```

## 参数来源

所有参数统一位于：

```text
nwnet/parameters.py
```

第二部分使用的参数由总流程参数派生，包括：

```text
--network-method
--min-weight
--min-cc-size-for-representatives
--max-representatives
--skip-largest-meta-components
--max-meta-component-protein-count
--align-method
--cpus
--min-identity
--min-coverage
--max-evalue
--weighting
--force
```

## 文件结构

四个部分的总文件结构单独保存在：

```text
docs/reports/project-file-structure.zh.md
```

本节只列出第二部分需要关注的局部结构。

```text
nwnet/
  parameters.py          全流程统一参数定义
  pipeline.py            总流程：第一部分 -> 第二部分
  cli.py                 命令行入口
  core/memory.py         阶段间内存释放与 Linux malloc_trim

  network_optimization/
    pipeline.py          第二部分主流程
    graph_io.py          网络与映射表读写
    base_filters.py      去重、RBH、cutoff、GBR
    graph_utils.py       CC、weighted degree、Jaccard
    representatives.py   代表序列选择
    sequences.py         按 protein_index 提取序列
    meta_graph.py        CC meta-graph
    jobs.py              跨 CC all-to-all 断点续接状态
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

第二部分新增测试覆盖：

- Cross-CC all-to-all 只生成代表序列直接支持的 CC pair。
- 不再将同一个 meta-component 内所有 CC 两两展开。
- RBH 必须依赖真实双向 hit；单向 hit 不会被错误当成 RBH。
- GBR 方法使用每个 query 蛋白自己的 RBH 动态阈值，而不是全局最低 RBH 阈值。
- 默认 connected components 使用 Union-Find，不构造 BFS 邻接表。
