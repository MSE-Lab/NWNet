# NWNet `phylo` 子命令使用说明

本文档详细介绍 `nwnet phylo` 子命令的功能、输入格式、参数、流程算法、输出内容及使用示例，帮助用户基于 single-copy core 直系同源基因快速构建一棵 supermatrix 物种树。

## 一、功能概述

`nwnet phylo` 用于基于**single-copy core 直系同源基因**构建一棵简单的 supermatrix 物种树，典型使用场景包括：

```text
1. 在完成 nwnet run（或其他工具）的 Orthogroups 推断后，快速获得一棵反映基因组间系统发育关系的粗略参考树；
2. 在做 pan-genome 分析（nwnet pan）之外，同时获得一棵可用于后续可视化/分组解读的物种树；
3. 作为更严谨系统发育分析（iqtree/raxml、bootstrap 支持率检验等，计划以独立子程序实现）之前的快速预览。
```

设计上刻意保持简单：`nwnet phylo` **只负责流程编排**（single-copy 基因抽取 → 比对 → 修剪 → 串联 → 建树），不重新实现比对/建树算法，而是依次调用三个成熟的第三方命令行工具完成核心计算：

```text
1. 复用 pan 模块的逻辑，从 Orthogroups 结果中筛选出 single-copy core 直系同源基因；
2. 对每个基因，用 mafft 做多序列比对；
3. 用 trimAl 对比对结果做质量修剪；
4. 将所有修剪后的单基因比对按基因组名首尾串联成一个 supermatrix；
5. 用 FastTree 对 supermatrix 建一棵近似最大似然树，输出 Newick 格式。
```

命令注册在 `nwnet/parameters.py`（参数定义 `add_phylo_arguments`）与 `nwnet/cli.py`（执行逻辑），核心算法与报告生成位于 `nwnet/phylo/` 包：

```text
nwnet/phylo/loader.py     基因序列加载、single-copy 核心基因筛选、氨基酸/核苷酸类型检测
nwnet/phylo/external.py   外部工具（mafft/trimAl/FastTree）查找与 subprocess 执行封装
nwnet/phylo/align.py      mafft 比对封装
nwnet/phylo/trim.py       trimAl 修剪封装
nwnet/phylo/concat.py     多基因比对拼接为 supermatrix，含 partition 坐标
nwnet/phylo/tree.py       FastTree 建树封装
nwnet/phylo/report.py     编排全流程、终端摘要 / Markdown 报告 / JSON 导出
```

`phylo` 复用了 `nwnet/pan/loader.py` 的 Orthogroups 解析逻辑（`PanGenomeData`）和 `nwnet/pan/stats.py` 的 `single_copy_core` 筛选逻辑，因此输入文件格式、基因组名推断方式与 `nwnet pan`/`nwnet compare` 完全一致。

## 二、外部依赖说明

`mafft`、`trimAl`、`FastTree` 均为**外部命令行工具**，不通过 pip 安装，需要用户自行安装（例如通过 conda：`conda install -c bioconda mafft trimal fasttree`），并确保其在 `PATH` 中，或通过 `--mafft-bin`/`--trimal-bin`/`--fasttree-bin` 显式指定可执行文件路径（可以是绝对路径，也可以是 PATH 上的命令名）。

程序启动时（`nwnet/phylo/external.py::find_executable`）会**先一次性检测这三个工具是否可用**，缺失时立即给出清晰报错（提示需要安装或用 `--xxx-bin` 指定路径），而不是等到运行到中途某个 `subprocess` 调用失败才崩溃。外部命令执行失败（非零退出码）时，会抛出 `ExternalToolError`，并附带最后 2000 字符的 stderr 内容，便于定位具体是哪个基因比对/修剪/建树步骤出了问题。

## 三、命令行用法

```bash
nwnet phylo \
    -i path/to/orthogroups_result \
    --fasta-dir path/to/genome_fasta_dir \
    -o ./phylo_report
```

其中 `--fasta-dir` 是原始蛋白（或核酸）FASTA 所在目录，即 `nwnet run` 的输入目录格式（每个基因组一个 FASTA 文件），用于提取 single-copy core 基因的实际序列。

### 参数说明

| 参数 | 简写 | 是否必需 | 默认值 | 说明 |
| :--- | :--- | :--- | :--- | :--- |
| `--input` | `-i` | 是 | - | Orthogroups 结果路径（文件或目录，格式同 `pan`/`compare`） |
| `--fasta-dir` | - | 是 | - | 原始基因组蛋白/核酸 FASTA 所在目录，每个基因组一个文件 |
| `--output-dir` | `-o` | 是 | - | 输出目录（supermatrix.fasta、tree.nwk、partitions.txt、report.md、summary.json） |
| `--format` | - | 否 | `auto` | 输入文件格式，可选 `auto`/`txt`/`nwnet_txt`/`orthofinder_tsv`/`two_column_tsv` |
| `--genome-map` | - | 否 | `None` | 可选的 `gene_id<TAB>genome` 两列映射文件，优先于自动推断 |
| `--genome-delimiter` | - | 否 | `_` | 自动推断基因组前缀时使用的分隔符（`orthofinder_tsv` 格式忽略此参数） |
| `--core-threshold` | - | 否 | `0.99` | 判定 Core 分类（进而筛选 single-copy core）的基因组存在比例阈值 |
| `--max-genes` | - | 否 | `None`（不限制） | 用于建树的 single-copy core 基因数量上限，超出则随机抽样 |
| `--min-genes` | - | 否 | `4` | 建树所需的最少可用 single-copy core 基因数，不足则报错终止 |
| `--trimal-mode` | - | 否 | `automated1` | trimAl 修剪模式：`automated1`/`gappyout`/`strict`/`strictplus`/`nogaps`/`noallgaps` |
| `--mafft-bin` | - | 否 | `mafft` | mafft 可执行文件路径或 PATH 上的命令名 |
| `--trimal-bin` | - | 否 | `trimal` | trimal 可执行文件路径或 PATH 上的命令名 |
| `--fasttree-bin` | - | 否 | `FastTree` | FastTree 可执行文件路径或 PATH 上的命令名 |
| `--threads` | - | 否 | `1` | 传给 mafft 的线程数（`mafft --thread`），单基因内部并行 |
| `--jobs` | - | 否 | `1` | 并行处理的单基因比对/修剪任务数（跨基因并行） |
| `--keep-intermediates` / `--no-keep-intermediates` | - | 否 | `True` | 是否保留 `gene_alignments/` 下每个基因的原始/比对/修剪中间文件 |
| `--seed` | - | 否 | `42` | `--max-genes` 触发随机抽样时使用的随机种子 |
| `--force` | `-f` | 否 | `False` | 输出目录已存在且非空时，是否强制覆盖 |

## 四、支持的输入格式

`-i/--input` 的路径解析、格式自动识别（`auto`/`txt`/`nwnet_txt`/`orthofinder_tsv`/`two_column_tsv`）与基因组名推断方式，均直接复用 `nwnet pan`/`nwnet compare` 的加载逻辑（`nwnet/pan/loader.py`），此处不再重复列出具体格式细节，请参阅 `docs/reports/nwnet-pan-user-guide.zh.md` 或 `docs/reports/nwnet-compare-user-guide.zh.md` 的"支持的输入格式"章节。

`--fasta-dir` 指向的目录中，每个基因组对应一个 FASTA 文件（支持的扩展名与 `nwnet run` 的输入一致，见 `nwnet/initial_network/fasta.py::FASTA_EXTENSIONS`），FASTA header 的第一个空白分隔字段被视为基因 ID，需要与 Orthogroups 结果中引用的基因 ID 完全一致，否则该基因所属的 orthogroup 会被跳过（见下文"缺失序列处理"）。

## 五、流程算法详解

### 1. Single-copy core 基因筛选（`nwnet/pan/stats.py::compute_pan_stats`）

复用 `pan` 模块的统计逻辑：先按 `--core-threshold` 划分 Core/SoftCore/Shell/Cloud，再从 Core 分类中筛选出**在所有基因组中都恰好出现 1 次**的直系同源群，即 `single_copy_core`。

> **注意**：这里要求的是**严格 100% 存在、且每个基因组恰好 1 份拷贝**，不接受"部分基因组缺失后用 gap 填充"的近似 core（即使 `--core-threshold` 设置为小于 1.0 的值，`single_copy_core` 本身的判定标准依然是严格 100% + 单拷贝），以避免 supermatrix 出现大段 gap 影响树的准确性。若筛选出的数量少于 `--min-genes`，会立即报错终止（提示可尝试降低 `--core-threshold` 或检查输入数据）。

### 2. 基因抽样（`select_single_copy_genes`）

若 `--max-genes` 指定了上限且筛选出的 single-copy core 数量超过该上限，会使用 `--seed` 初始化的随机数生成器（`random.Random`）做无放回抽样，抽样结果按 orthogroup ID 排序后使用，保证同一 `--seed` 下结果可重复。

### 3. 序列提取与 ID 保留（`extract_gene_records`）

对每个待用的 orthogroup，从 `--fasta-dir` 解析出的全部序列（`load_gene_sequences`）中查找其成员基因的序列。**关键设计**：提取结果的 key 是**原始基因 ID**（如 `G1_0`），而不是基因组 ID，这样落盘的原始/比对/修剪 FASTA 文件都能追溯到具体基因，便于后续复用或排查某个基因的比对质量问题；只有在最终拼接 supermatrix 这一步（见下文），才会把基因 ID 翻译为基因组 ID。

若某个 orthogroup 的任一成员基因在 `--fasta-dir` 中找不到序列，或成员基因覆盖的基因组数量与去重后的基因组集合大小不一致（说明该 orthogroup 并非严格单拷贝或有缺失），该 orthogroup 会被跳过并计入 `n_genes_skipped`。

### 4. 序列类型检测（`detect_alphabet`）

抽样前 20 个已加载的基因序列，统计字符是否主要落在 `ACGTUN` 集合内（比例 > 90% 判定为核酸），据此决定 mafft/FastTree 使用蛋白还是核酸模式（FastTree 的 `-nt` 参数）。

### 5. 单基因比对 + 修剪（并行，`_align_and_trim_one`）

对每个 usable orthogroup 独立执行：

```text
1. 写出 <output-dir>/gene_alignments/<OG_ID>.raw.fasta   （header 为原始基因 ID）
2. mafft --quiet --auto [--thread N] <raw.fasta> > <OG_ID>.aligned.fasta
3. trimal -in <aligned.fasta> -out <OG_ID>.trimmed.fasta -<trimal-mode> -fasta
4. 解析修剪后的比对；若修剪后所有列都被去除（比对为空），该基因判定为失败
```

多个基因之间用 `ThreadPoolExecutor`（并发数 = `--jobs`）并行执行；单个基因内部的 mafft 线程数由 `--threads` 控制。任一基因比对/修剪失败（外部工具报错或修剪后为空）不会中断整体流程，只会记录到 `failed` 列表并计入最终报告的"跳过/失败"统计；若成功的基因数量最终少于 `--min-genes`，才会报错终止。

### 6. Supermatrix 拼接（`concatenate_alignments`）

将所有成功修剪的单基因比对按 orthogroup ID 排序后依次拼接：

```text
1. 对每个基因的比对，用 gene_to_genome 映射把 header 从"原始基因 ID"折叠为"基因组 ID"
   （这是整个流程中唯一发生 基因ID -> 基因组ID 折叠的步骤）；
2. 校验同一基因内所有序列长度一致（比对后应天然一致，若不一致会报错）；
3. 依次将每个基因的 [该基因组序列 或 等长的 gap 填充] 追加到该基因组的 supermatrix 字符串末尾；
4. 记录每个基因在 supermatrix 中的坐标区间（1-based，闭区间）为一条 partition。
```

由于 single-copy core 要求严格 100% 存在，正常情况下不会出现"该基因组在该基因上缺失需要 gap 填充"的场景；gap 填充逻辑主要作为鲁棒性保障（例如极端情况下某基因比对/修剪部分失败但仍保留在拼接列表中）。

### 7. 建树（`run_fasttree`）

对拼接完成的 `supermatrix.fasta` 直接调用 `FastTree`（核酸序列时附加 `-nt` 参数），输出单一 Newick 格式的树文件，不做 bootstrap 支持率计算，也不做模型选择。

## 六、输出内容

### 1. 终端摘要（始终打印，运行过程中同步输出阶段提示 + 进度条）

运行过程中会按阶段输出提示信息（工具检测结果、single-copy core 数量、加载序列数、序列类型、supermatrix 长度等），单基因比对/修剪阶段会显示实时进度条（完成数/总数）。运行结束后打印最终摘要：

```text
==================== Phylogenetic (Supermatrix) Analysis Summary ====================
Dataset (Orthogroups): 5 genomes

[Single-copy Core Genes]
  Single-copy core orthogroups found: 6
  Selected for tree building:         6
  Used (successfully aligned/trimmed): 6
  Skipped/failed:                      0

[Supermatrix]
  Sequence type: protein
  trimAl mode: automated1
  Alignment length: 480 columns
  Output: /path/to/output/supermatrix.fasta

[Tree]
  FastTree Newick output: /path/to/output/tree.nwk
=======================================================================================
```

若存在跳过/失败的 orthogroup，会在摘要末尾追加一段 `[Skipped Orthogroups]`，列出前 10 个 ID（超出部分显示 `+N more`）。

### 2. 输出文件（写入 `-o/--output-dir`）

| 文件/目录 | 内容 |
| :--- | :--- |
| `report.md` | 完整 Markdown 报告：数据集概览、single-copy core 筛选统计、supermatrix 构建说明、Newick 树文本、（如有）跳过的 orthogroup 列表 |
| `summary.json` | 结构化摘要：基因组列表、各阶段基因数量统计、supermatrix 长度、序列类型、partition 坐标表、文件路径，便于脚本自动化解析 |
| `supermatrix.fasta` | 拼接后的 supermatrix（每个基因组一条序列，header 为基因组 ID） |
| `partitions.txt` | 各基因在 supermatrix 中的坐标区间，四列：`cluster_id  start  end  length`（1-based，闭区间） |
| `tree.nwk` | FastTree 输出的 Newick 格式物种树 |
| `gene_alignments/*.raw.fasta` | 每个基因的原始序列（header 为原始基因 ID），`--keep-intermediates` 时生成 |
| `gene_alignments/*.aligned.fasta` | mafft 比对结果（header 仍为原始基因 ID） |
| `gene_alignments/*.trimmed.fasta` | trimAl 修剪结果（header 仍为原始基因 ID），用于拼接 supermatrix 的最终输入 |

默认 `--keep-intermediates` 为真，保留 `gene_alignments/` 目录，便于排查某个基因的比对/修剪质量；设为 `--no-keep-intermediates` 则在建树完成后自动删除该目录。若输出目录已存在且非空，默认会报错并提示使用 `-f/--force` 覆盖。

## 七、使用示例

### 示例 1：最基本用法，使用默认参数

```bash
nwnet phylo \
    -i test_ecoli_GBR_bitscore/Orthogroups.txt \
    --fasta-dir test_ecoli_GBR_bitscore/fasta \
    -o ./phylo_report
```

### 示例 2：限制基因数量并开启并行加速

```bash
nwnet phylo \
    -i test_ecoli_GBR_bitscore/Orthogroups.txt \
    --fasta-dir test_ecoli_GBR_bitscore/fasta \
    -o ./phylo_report \
    --max-genes 100 \
    --jobs 8 \
    --threads 2 \
    -f
```

### 示例 3：显式指定外部工具路径（例如工具安装在独立的 conda 环境中）

```bash
nwnet phylo \
    -i test_ecoli_GBR_bitscore/Orthogroups.txt \
    --fasta-dir test_ecoli_GBR_bitscore/fasta \
    -o ./phylo_report \
    --mafft-bin /opt/miniconda3/envs/orthofinder2/bin/mafft \
    --trimal-bin /opt/miniconda3/envs/orthofinder2/bin/trimal \
    --fasttree-bin /opt/miniconda3/envs/orthofinder2/bin/FastTree
```

### 示例 4：核心基因数量不足时的降级策略

若默认 `--core-threshold 0.99` 下 single-copy core 数量过少，可适当降低阈值以放宽 Core 分类的判定（但 single-copy 仍要求严格 100% 存在），或在数据集本身基因组差异较大时，检查输入数据是否存在质量问题：

```bash
nwnet phylo \
    -i test_ecoli_GBR_bitscore/Orthogroups.txt \
    --fasta-dir test_ecoli_GBR_bitscore/fasta \
    -o ./phylo_report \
    --core-threshold 0.95 \
    --min-genes 10
```

## 八、设计取舍

```text
1. 仅要求 single-copy core 基因在所有基因组中都恰好存在 1 份拷贝（严格 100% 覆盖），不接受部分
   缺失后用 gap 填充，以避免 supermatrix 出现大段 gap 影响树的准确性；
2. 单基因的原始/比对/修剪 FASTA 始终保留原始基因 ID，只有在拼接 supermatrix 这一步才折叠为
   基因组 ID，便于后续复用单基因比对文件或排查某个基因的比对质量问题；
3. 不做模型选择、bootstrap 支持率检验、多基因树一致性分析（gene tree - species tree
   reconciliation）等复杂功能，只做"比对 -> 修剪 -> 拼接 -> 建树"这条最短路径；
4. 如果后续需要更严谨的系统发育分析（如调用 iqtree/raxml、支持率检验、物种树/基因树协调、
   基于 presence/absence 的基因内容树等），计划用单独的子程序实现，不在 phylo 范围内继续叠加复杂度。
```

## 九、相关代码位置

```text
nwnet/parameters.py       add_phylo_arguments / phylo_parameters_from_args / PhyloParameters
nwnet/cli.py               phylo 子命令的执行入口
nwnet/phylo/loader.py      基因序列加载（load_gene_sequences）、single-copy 基因抽样
                           （select_single_copy_genes）、序列提取（extract_gene_records）、
                           序列类型检测（detect_alphabet）
nwnet/phylo/external.py    外部工具查找（find_executable）与 subprocess 执行封装（run_command）、
                           ExternalToolError
nwnet/phylo/align.py       mafft 比对封装（run_mafft）、FASTA 写出（write_fasta）
nwnet/phylo/trim.py        trimAl 修剪封装（run_trimal）
nwnet/phylo/concat.py      多基因比对拼接为 supermatrix（concatenate_alignments）、
                           GenePartition、比对解析（parse_alignment）
nwnet/phylo/tree.py        FastTree 建树封装（run_fasttree）
nwnet/phylo/report.py      编排全流程（run_phylo_analysis）、终端摘要
                           （format_terminal_summary）、Markdown/JSON 报告
                           （generate_markdown_report / write_phylo_reports）、PhyloResult
tests/test_phylo.py        对应单元测试（含使用真实 mafft/trimal/FastTree 的端到端集成测试）
```
