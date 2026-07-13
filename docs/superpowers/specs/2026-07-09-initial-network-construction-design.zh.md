# 初始网络构建设计

## 范围

本文档描述 NWNet 的第一阶段：从按基因组组织的蛋白 FASTA 文件构建初始蛋白相似性网络。

本阶段从一个 genome FASTA 目录开始，输出一个基于整数 ID 的蛋白相似性网络。后续的网络处理和适应性 MCL 聚类不包含在本文档范围内。

## 目标

- 接收多个蛋白 FASTA 文件，每个文件代表一个基因组。
- 构建基因组级小世界网络，用于决定哪些基因组对需要比较。
- 并行执行基因组对比较任务。
- 将基因组和蛋白名称映射为整数 ID，降低后续网络处理的内存开销。
- 生成过滤后的蛋白-蛋白相似性边，作为初始蛋白网络。
- 支持断点续接，使中断后的任务可以安全继续运行。

## 输入

主要输入是一个包含蛋白 FASTA 文件的目录。建议支持的文件扩展名包括 `.faa`、`.fa` 和 `.fasta`。

每个 FASTA 文件代表一个基因组。当前实现支持两类 FASTA header。

第一类是基因组前缀格式：

```text
>genome_id|local_protein_id optional description
```

示例：

```text
>GCA_002494365.2|ORF_00008 unannotated protein
MPVSCYLCIFLNVGLGEGSALPVGVPVPWPSPTPPTGWLKCNGAAFSAEEYPELAKVYPT
```

完整蛋白 ID 为：

```text
GCA_002494365.2|ORF_00008
```

不能只使用后半部分的本地蛋白 ID，例如 `ORF_00008`，作为唯一蛋白键。不同基因组中可能存在相同的本地蛋白名称，因此必须使用完整的 `genome_id|local_protein_id`。

第二类是 UniProt 或通用 accession 格式：

```text
>sp|P14835|PSBH_SYNY3 Photosystem II reaction center protein H ...
>tr|A0A000|EXAMPLE Unreviewed protein ...
```

这类 header 中的 `sp` / `tr` 不是基因组 ID。程序使用 FASTA 文件名去掉 `.fasta`、`.faa` 或 `.fa` 后缀后的部分作为 `genome_id`，并使用 accession 作为 `protein_id`：

```text
<accession>
```

例如 `UP000000425_122586.fasta` 中的：

```text
>sp|P14835|PSBH_SYNY3 ...
```

会映射为：

```text
P14835
```

## ID 映射

系统在构建网络前创建整数 ID 映射。

基因组映射表：

```text
genome_index	genome_id	fasta_path
0	GCA_002494365.2	input/GCA_002494365.2.faa
```

蛋白映射表：

```text
protein_index	protein_id	genome_index	genome_id	local_protein_id
0	GCA_002494365.2|ORF_00008	0	GCA_002494365.2	ORF_00008
```

规则：

- 对 `genome_id|local_protein_id` 格式，`protein_id` 是完整的 `genome_id|local_protein_id` 字符串。
- 对 UniProt/accession 格式，`protein_id` 是 accession，例如 `P14835`。
- `protein_index` 在所有基因组范围内全局唯一。
- 内部网络文件使用整数 ID。
- 最终 orthogroup 输出时，再将整数 ID 映射回完整蛋白 ID。
- 如果完整蛋白 ID 重复，程序应报错。
- 对 `genome_id|local_protein_id` 格式，如果 FASTA header 中解析出的 genome ID 与同一文件内已有 genome ID 不一致，程序应报告该不一致。
- 对 UniProt/accession 格式，genome ID 来自文件名去掉后缀后的 stem，因此同一文件内允许同时出现 `sp|...` 和 `tr|...`。

## 基因组级小世界网络

基因组节点按输入 FASTA 文件名排序。这样在相同输入和相同随机种子的情况下，生成的小世界网络可复现。

基因组级网络使用与 NetworkX `newman_watts_strogatz_graph` 语义一致的 Newman-Watts-Strogatz 小世界构建逻辑。

实现步骤：

```text
按 genome_index 构建 k-neighbor ring
固定原始 ring edge 列表
对每条原始 ring edge，以概率 p 为该边源节点添加一条随机长程边
随机长程边不允许 self-loop，也不允许重复边
使用 seed 固定随机数生成器，保证可复现
```

参数：

- `n`：基因组数量。
- `k`：邻域大小。
- `p`：添加随机长程边的概率。
- `seed`：随机种子，用于保证可复现。

默认值：

- `k`：由 `n / 4` 计算得到。
- `p`：`0.2`。
- `seed`：固定默认值，例如 `42`。

`k` 的处理规则：

- 用户可以手动设置 `k`。
- 如果计算得到或用户输入的 `k` 不是偶数，程序将其加一，调整为下一个偶数。
- 如果用户输入的 `k` 不是偶数，程序需要在屏幕上打印提醒，说明 `k` 已被调整为下一个偶数。
- `k` 必须限制在当前基因组数量允许的合法范围内。

程序不自动修复不连通的小世界网络。用户根据输出的网络指标自行调整 `k` 和 `p`。

基因组网络输出：

```text
output/genome_network/genome_edges.tsv
output/genome_network/genome_network_metrics.json
```

建议的基因组边字段：

```text
source_genome_index	target_genome_index	source_genome_id	target_genome_id
```

建议输出的网络指标：

- 节点数
- 边数
- 平均度
- 网络是否连通
- 连通分量数量
- 最大连通分量大小
- 平均聚类系数
- 平均最短路径长度

如果网络不连通，平均最短路径长度只在最大连通分量上计算，并且必须在指标文件中明确说明。

## 基因组对比较任务

小世界基因组网络中的每条边对应一个基因组对比较任务。

比较任务的单位是基因组对。每个任务产生的相似性结果是这两个基因组之间的蛋白-蛋白 hits。

本阶段不进行同一基因组内部比较。

支持的搜索后端：

- `diamond`：默认后端
- `blastp`：可选后端
- `mmseqs2`：可选后端

第一阶段不支持导入已有 tabular hit 文件。

## 并行执行

基因组对任务彼此独立，可以并行运行。

用户只需要输入总 CPU 数：

```text
--cpus 100
```

程序自动决定：

- 同时运行多少个基因组对任务
- 每个任务分配多少个 CPU 线程

规则：

- 单个任务最少使用 `1` 个 CPU。
- 单个任务最多使用 `4` 个 CPU。
- 并行任务数不能超过尚未完成的基因组对任务总数。
- 实际调度的 CPU 总数不能超过用户输入的 `--cpus`。
- 调度器应尽量使用满用户给定的 CPU 预算。
- 如果多个组合使用的 CPU 总数相同，优先选择单个任务 CPU 数更多的组合。

例如，如果总共有 `100` 个未完成的基因组对任务，用户设置 `--cpus 100`，程序应自动调度为 `25` 个并行任务，每个任务使用 `4` 个 CPU。

实现规则：

依次评估 `1` 到 `min(4, cpus)` 之间的候选 `threads_per_job`。对每个候选值计算：

```text
parallel_jobs = min(unfinished_job_count, floor(cpus / threads_per_job))
used_cpus = parallel_jobs * threads_per_job
```

选择 `used_cpus` 最大的组合；如果并列，则选择 `threads_per_job` 更大的组合。在后端支持时，将选中的 `threads_per_job` 传递给搜索工具。

## Hit 过滤与边权

每个基因组对比较产生蛋白-蛋白 hits。hits 在进入初始蛋白网络前需要过滤。

默认过滤阈值：

- identity >= 20%
- coverage >= 50%
- e-value <= 1e-5

coverage 计算方式：

```text
coverage = min(alignment_length / query_length, alignment_length / subject_length)
```

默认边权：

```text
weight = identity / 100
```

可选边权策略：

- 归一化 bit score
- e-value 负对数转换

所有边权策略都应输出适合加权图处理的数值。

## 断点续接

每个基因组对任务写入独立目录：

```text
output/alignments/0__1/
  hits.tsv
  status.json
```

目录名使用排序后的 genome 整数 ID。

安全写入流程：

1. 先将过滤后的 hits 写入 `hits.tmp.tsv`。
2. 任务成功后，将 `hits.tmp.tsv` 原子替换或重命名为 `hits.tsv`。
3. 最后写入 `status.json`，并将 `status` 标记为 `done`。

一个任务只有同时满足以下条件，才视为完成：

- `status.json` 存在
- `status.json.status == "done"`
- `hits.tsv` 存在

仅存在 `hits.tsv` 不能作为跳过任务的依据。

`status.json` 应包含足够信息，避免参数改变后误复用旧结果：

```json
{
  "job_id": "0__1",
  "query_genome_index": 0,
  "subject_genome_index": 1,
  "query_genome_id": "GCA_002494365.2",
  "subject_genome_id": "GCA_XXXXXXXXX.X",
  "align_method": "diamond",
  "status": "done",
  "started_at": "2026-07-09T10:30:00",
  "finished_at": "2026-07-09T10:33:21",
  "exit_code": 0,
  "hits_file": "hits.tsv",
  "num_hits": 1842,
  "parameters": {
    "min_identity": 20,
    "min_coverage": 0.5,
    "max_evalue": "1e-5",
    "weighting": "identity",
    "align_method": "diamond"
  }
}
```

当前实现包含：

- 默认跳过同时具备 `status.json.status == "done"` 和 `hits.tsv` 的已完成任务。
- failed / incomplete / missing 的任务会继续运行。
- `--force`：即使任务已标记为完成，也强制重跑。

第一阶段输出中不需要 `command.txt` 或 `stderr.log`。

## 单个比较任务的 Hit 输出

单个任务的 hit 文件：

```text
output/alignments/0__1/hits.tsv
```

建议字段：

```text
query_protein_index	subject_protein_index	query_genome_index	subject_genome_index	identity	coverage	evalue	bitscore	weight
0	892	0	1	43.2	0.71	1e-20	88.5	0.432
```

该文件使用整数 ID，不使用完整蛋白名称。

## 初始蛋白网络输出

所有已完成任务的 hit 文件合并为：

```text
output/initial_network/initial_protein_network.tsv
```

该文件只使用整数蛋白 ID。

建议字段：

```text
source_protein_index	target_protein_index	weight	identity	coverage	evalue	bitscore
0	892	0.432	43.2	0.71	1e-20	88.5
```

这是第一阶段交给第二阶段网络处理的输出。

## 输出目录结构

```text
output/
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
    0__1/
      hits.tsv
      status.json
  manifests/
    comparison_jobs.tsv
  initial_network/
    initial_protein_network.tsv
```

`comparison_jobs.tsv` 用于汇总所有基因组对任务及其当前状态，方便用户快速查看进度和排查中断任务。

## 校验与错误处理

第一阶段实现应校验：

- 输入目录存在
- 至少包含两个 FASTA 文件
- 每个 FASTA header 能按 `genome_id|local_protein_id` 或 UniProt/accession 格式解析
- 完整蛋白 ID 全局唯一
- genome ID 可以一致映射
- `k` 调整后处于合法范围
- `--cpus` 至少为 `1`
- 选择的搜索后端可用，或给出清晰错误信息
- 已完成任务同时具备 `status.json` 和 `hits.tsv`

需要在屏幕上打印提醒的情况：

- 用户输入的奇数 `k` 被调整为下一个偶数
- 基因组小世界网络不连通
- 平均最短路径长度只在最大连通分量上计算
