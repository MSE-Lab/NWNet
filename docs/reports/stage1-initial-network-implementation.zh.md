# 第一部分实现报告：初始序列相似性网络构建

## 当前调用方式

现在 NWNet 按一套完整流程调用，不再要求用户逐个模块运行。第一部分由总流程自动执行：

```text
python -m nwnet run --input-dir <fasta_dir> --output-dir <output_dir>
```

第一部分输出会自动作为第二部分输入。

## 第一部分功能

第一部分完成以下工作：

1. 读取按基因组组织的蛋白 FASTA 文件。
2. 生成整数 ID 映射。
3. 构建小世界基因组比较网络。
4. 对小世界网络中有连接的基因组对进行双向蛋白 hit 计算。
5. 过滤 hit 并生成初始蛋白相似性网络。
6. 支持孤立未分配基因回补比对机制（`--unassigned-makeup`）：扫描未获得比对命中的孤立蛋白，全库单次检索补齐同源边。
7. 支持并行调度与断点续接。

小世界网络构建使用与 NetworkX `newman_watts_strogatz_graph` 语义一致的 Newman-Watts-Strogatz 逻辑：先构建 `k` 邻域 ring，固定原始 ring edge 列表，然后对每条原始 ring edge 以概率 `p` 尝试添加一条不重复、非 self-loop 的随机长程边。

## 屏幕输出

第一部分运行时会打印关键进度信息，包括：

- 正在读取的 FASTA 输入目录。
- 发现的 FASTA 文件数量。
- 解析得到的基因组数量和蛋白数量。
- 小世界网络参数 `n/k/p/seed`。
- 小世界网络指标：边数、是否连通、连通分量数量、平均聚类系数。
- 基因组对比对任务总数、待运行任务数。
- CPU 自动调度结果：并行任务数、每个任务线程数、实际使用 CPU 数。
- 基因组对比对进度条，例如 `[2026-07-10 21:35:12] Genome-pair alignment: [##########--------------------] 20/100 ( 20.0%)`。
- 初始蛋白网络边数和输出路径。

以上屏幕输出会同步追加保存到总输出目录下的 `nwnet.log`。

FASTA header 支持两类格式。

第一类是原始设计中的基因组前缀格式：

```text
>genome_id|local_protein_id optional description
```

例如：

```text
>GCA_002494365.2|ORF_00008 unannotated protein
```

内部不会只使用 `ORF_00008`，而是使用完整的：

```text
GCA_002494365.2|ORF_00008
```

这样可以避免不同基因组中本地 ORF 名称重复。

第二类是 UniProt/通用 accession 格式：

```text
>sp|P14835|PSBH_SYNY3 Photosystem II reaction center protein H ...
>tr|A0A000|EXAMPLE Unreviewed protein ...
```

这类 header 中的 `sp` / `tr` 不是基因组 ID，而是 UniProt 数据库来源。程序会使用 FASTA 文件名去掉后缀后的部分作为 `genome_id`，并使用 accession 作为 `protein_id`：

```text
<accession>
```

其中 `<accession>` 是 UniProt header 第二个字段。

例如文件名为：

```text
UP000000425_122586.fasta
```

则蛋白 ID 会变为：

```text
P14835
```

这样可以兼容同一个文件中同时出现 `sp|...` 和 `tr|...`。如果不同文件中出现完全相同 accession，程序仍会按全局唯一性规则报错。

## 输出文件

第一部分输出位于总输出目录下：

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

`proteins.tsv` 字段：

```text
protein_index	protein_id	genome_index	genome_id	local_protein_id
```

`protein_sequences.faa` 会保留，作为后续第二部分按 `protein_index` 提取代表序列的统一序列来源。

`genome_fastas/` 中保存每个基因组的规范化 FASTA。第一部分实际比对时使用这些规范化 FASTA，保证外部比对工具输出的 query/subject ID 与内部 `protein_id` 完全一致。

小世界网络中的一条基因组连接会展开为两个有向比对任务：

```text
genome_i -> genome_j
genome_j -> genome_i
```

因此 `alignments/<genome_i>__<genome_j>/hits.tsv` 保留真实 query/subject 方向，后续 RBH 会基于这些有向 hit 判断，不再用单向结果推断反向 best hit。

当 `--align-method diamond` 时，第一部分会在 `output/intermediates/alignments/databases/diamond/` 为每个作为 subject 的基因组缓存一个 DIAMOND 数据库。同一个 subject genome 被多个查询任务使用时会复用数据库，减少双向比对带来的重复建库开销。

`initial_protein_network.tsv` 字段：

```text
source_protein_index	target_protein_index	weight	identity	coverage	evalue	bitscore
```

第一部分合并各个 `alignments/<genome_i>__<genome_j>/hits.tsv` 时采用流式写入：程序逐个读取已完成任务的 `hits.tsv` 并直接写入 `initial_protein_network.tsv`，只保留累计边数，不再先构造完整 `merged_hits` 列表。这可以减少大数据集在第一阶段末尾的峰值内存。

## 参数来源

参数已经集中到统一文件：

```text
nwnet/parameters.py
```

不再在每个模块内部单独维护参数文件。

第一部分使用的参数由总流程参数派生，包括：

```text
--input-dir
--output-dir
--align-method
--cpus
--k
--p
--seed
--min-identity
--min-coverage
--max-evalue
--weighting
--force
```

断点续接行为：

- 默认跳过已经 `done` 且与本次运行参数一致的有向任务。
- 复用任务时会校验 genome-pair、`align_method`、`min_identity`、`min_coverage`、`max_evalue` 和 `weighting`。
- 如果修改了上述任一参数，旧 `hits.tsv` 会被视为过期并重新运行。
- failed / incomplete / missing 的任务会继续运行。
- `--force` 会强制重跑所有可断点续接任务。

## 文件结构

四个部分的总文件结构单独保存在：

```text
docs/reports/project-file-structure.zh.md
```

本节只列出第一部分需要关注的局部结构。

```text
nwnet/
  parameters.py          全流程统一参数定义与 CLI 参数注册
  pipeline.py            总流程调度，第一部分由这里调用
  cli.py                 命令行入口

  core/
    models.py            通用数据结构
    io_utils.py          通用文件 IO
    memory.py            阶段间内存释放与 Linux malloc_trim
    scheduler.py         CPU 自动调度

  alignment/
    base.py              比对后端公共基类
    factory.py           align_method 到具体后端的选择
    diamond.py           DIAMOND 后端
    blastp.py            BLASTP 后端
    mmseqs.py            MMseqs2 后端
    hits.py              hit 解析、过滤、权重计算

  initial_network/
    pipeline.py          第一部分处理流程
    fasta.py             FASTA 解析与 ID 校验
    mapping.py           映射表与 protein_sequences.faa 输出
    small_world.py       小世界基因组网络
    jobs.py              基因组对比对任务状态
    makeup.py            Stage 1 孤立基因回补比对机制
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
