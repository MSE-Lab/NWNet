# NWNet `--weighting normalized_bitscore` 开发方案

> 目标：为 `nwnet run` 的 `--weighting` 参数新增 `normalized_bitscore` 选项，
> 实现 OrthoFinder 式的「按长度 + 物种对偏差」归一化 bitscore 权重。
> 本文档基于当前代码（HEAD，2026-09-14 前后）的准确数据流撰写，含逐文件、逐函数的改动点。

---

## 1. 背景与依据

### 1.1 为什么需要这个选项

在当前 `--weighting bitscore` 下，边权重 = 原始 DIAMOND bitscore。原始 bitscore 存在两个系统性偏差：

1. **长度偏差**：长蛋白对齐更易得到高 bitscore，导致「长蛋白之间」的边系统性偏强；
2. **物种对偏差**：不同物种对的进化距离不同，导致「同一物种对内」的 bitscore 基线水平不同。

OrthoFinder 的做法是：对每一对物种，用「长度乘积 Lq×Lh」拟合出分数-长度幂律
`log10(S) = a·log10(Lq·Lh) + b`，再用它把原始 bitscore 归一化，作为 MCL 的边权重。
这样能放大「直系同源（S）边」与「旁系同源（D）边」的分歧，使 MCL 分得更清。

### 1.2 已有实验结论（决定方案取舍）

在 QfO 参考蛋白组（78 个跨域物种）上的离线实验表明：

| 归一化方式 | 效果 |
|---|---|
| `fixed`（`S/√(Lq·Lh)`，零拟合） | 与 raw 几乎无差异，**无效** |
| `fit_ab`（拟合 a,b 但**不做 binning**） | 边际、不一致，**近似无效** |
| `fit_ab_bin`（拟合 a,b + **按 Lf 分 bin 取 top 95%**） | **有效**：TreeFam-A 精度 +2.5pp、F1 +1.1pp（在 relaxed 配置上） |

**结论**：必须实现 OrthoFinder 的**完整方法**（按 Lf 排序 → 分 bin → 每 bin 取 top 95% → 拟合），
零拟合或省略 binning 的简化版都不可用。该选项应作为**可选 weighting**（默认仍为 `identity`），
不应设为默认。

---

## 2. 现状：`--weighting` 的完整数据流

### 2.1 参数定义

`nwnet/parameters.py`：

- 第 221 行：`run.add_argument("--weighting", default="identity", choices=["identity", "bitscore", "evalue"], ...)`
- 该值经 `InitialNetworkParameters.weighting`、`NetworkOptimizationParameters.weighting` 透传到 Stage 1 / Stage 2。

### 2.2 权重计算函数（唯一点）

`nwnet/alignment/hits.py` 第 21–30 行：

```python
def compute_weight(identity: float, bitscore: float, evalue: float, weighting: str) -> float:
    if weighting == "identity":
        return identity / 100.0
    if weighting == "bitscore":
        return bitscore
    if weighting == "evalue":
        return -math.log10(evalue) if evalue > 0 else 300.0
    raise ValueError(f"Unsupported weighting strategy: {weighting}")
```

该函数在**比对结果解析时逐条调用**（单条、无全局上下文），是当前唯一的权重落点。

### 2.3 权重的三个「落点」

权重 `hit.weight` 在解析比对时被计算并写入，之后贯穿整条管线：

| # | 位置 | 文件/函数 | 说明 |
|---|---|---|---|
| 1 | Stage 1 初始网络比对 | `nwnet/initial_network/pipeline.py` 的 `run_one_job`（第 237 行调用 `parse_backend_hits`） | 每个基因组对 job 的 hits |
| 1b | Stage 1 unassigned makeup | `nwnet/initial_network/makeup.py`（第 209 行传 `weighting`） | 未分配蛋白的补比对，同属初始网络 |
| 2 | Stage 2 代表序列比对 | `nwnet/network_optimization/pipeline.py` 的 `run_representative_alignment`（第 289 行调用 `parse_indexed_backend_hits`） | 跨 CC 代表边 |
| 3 | Stage 2 CC 对全比对 | `nwnet/network_optimization/pipeline.py` 的 `run_one_cc_pair_job`（第 504 行调用 `parse_indexed_backend_hits`） | 跨 CC 补边 |

### 2.4 数据载体（关键字段）

`nwnet/alignment/hits.py` 的 `AlignmentHit`（来自 `nwnet/core/models.py`）：

- `query_protein_index` / `subject_protein_index`
- `query_genome_index` / `subject_genome_index`
- `identity` / `coverage` / `evalue` / **`bitscore`（原始 bitscore）** / **`weight`（所选 weighting 的权重）**

`nwnet/network_optimization/graph_io.py`：

- `WeightedEdge`: `source` / `target` / `weight`
- `EdgeRecord(WeightedEdge)`: 额外含 `identity` / `coverage` / `evalue` / **`bitscore`**
- `ProteinInfo`: `protein_index` / `protein_id` / `genome_index` / `genome_id` / `local_protein_id`
  （**注意：没有长度字段**）

### 2.5 关键中间产物格式

- 初始网络 `intermediates/initial_network/initial_protein_network.tsv`：
  `source_protein_index \t target_protein_index \t weight \t identity \t coverage \t evalue \t bitscore`
- 比对命中 `intermediates/alignments/<job_id>/hits.tsv`（及 Stage 2 的 `hits.tsv`）：
  与 `AlignmentHit` 字段一致，含 `bitscore` 与 `weight` 两列。
- 基础网络 `base_network.tsv`：`source \t target \t weight`（仅三列，bitscore 已丢弃）。
- 优化网络 `optimized_network.tsv`：`source \t target \t final_weight`（MCL 的输入）。

### 2.6 Stage 2 权重处理顺序（重要）

`nwnet/network_optimization/pipeline.py` 的 `run_pipeline`：

1. 读初始网络 → 基础过滤（GBR/RBH/cutoff，**用 `edge.weight` 判定**）→ `base_network.tsv`；
2. 连通分量 → 代表序列 → 代表比对（落点 2）→ `representative_edges`；
3. meta-component → CC 对全比对（落点 3）→ `cc_pair_edges`；
4. 若 `cross_cc_weight_discount != 1.0`，对 `representative_edges` / `cc_pair_edges` **乘折扣**（第 169–175 行）；
5. `base_edges + representative_edges + cc_pair_edges` 合并去重 → Jaccard 权重更新 → `optimized_network.tsv`。

**关键点**：基础过滤（GBR/RBH）直接用 `edge.weight` 判定，因此「归一化发生在基础过滤之前还是之后」
会改变基础过滤的结果。详见 §4.2 设计决策 D1。

---

## 3. OrthoFinder 归一化算法（准确规格）

对每一**有向**基因组对 `(source_genome, target_genome)`（source=query、target=subject）：

1. 收集该对内所有非零 hits 的 `(bitscore S, query 全长 Lq, subject 全长 Lh)`；
2. 计算长度乘积 `Lf = Lq × Lh`；
3. 若命中数 `n < 100`：**不分 bin**，直接用全部数据拟合；
   否则按 `Lf` **升序排序**后分 bin，bin 大小：
   - `n > 5000` → 每 bin 1000 条；
   - `1000 < n ≤ 5000` → 每 bin 200 条；
   - `100 < n ≤ 1000` → 每 bin 20 条；
4. 每个 bin 内取 **top 95%**（`S >= 该 bin 的 95 分位数`），保留高分部分；
5. 对保留的 top hits 做 log-log 线性回归（`numpy.polyfit(deg=1)`）：
   `log10(S) = a · log10(Lf) + b`；
6. 归一化每条边的权重：
   `S_norm = S / (10^b · (Lq · Lh)^a)`；
7. 若某基因组对的命中数 **< 20**（样本太少无法稳健拟合），回退 `(a=0.5, b=0.0)`。

> 参考实现（已验证）：`qfo_local/scripts/offline_fitab_weight.py` 中的
> `top_percentile_binning` 与 `fit_all_pairs`。固化时应把这段逻辑迁入 `nwnet/` 正式模块，
> 并加上单元测试（见 §7）。

---

## 4. 总体设计

### 4.1 新增一个可复用的「归一化参数 + 归一化函数」模块

建议新建 `nwnet/weighting/normalized_bitscore.py`（或 `nwnet/alignment/normalized_bitscore.py`），
提供两个纯函数：

```python
def fit_per_pair(hits: Iterable[HitRecord]) -> dict[tuple[int, int], tuple[float, float]]:
    """按有向基因组对拟合 (a,b)。返回 {(source_genome, target_genome): (a, b)}。"""

def normalize_bitscore(bitscore: float, lq: float, lh: float, a: float, b: float) -> float:
    """S_norm = bitscore / (10**b * (lq * lh)**a)。"""
```

其中 `HitRecord` 只需 `(bitscore, query_length, subject_length, source_genome, target_genome)`。
`top_percentile_binning` 作为模块内部辅助函数实现。

### 4.2 设计决策

**D1：归一化发生在基础过滤之前还是之后？**

| 方案 | 含义 | 备注 |
|---|---|---|
| **A（推荐）** | Stage 1 归一化初始网络 → Stage 2 基础过滤用归一化权重 | 已被离线实验验证有效；实现简单 |
| B | 基础过滤仍用 raw bitscore，仅 MCL 权重归一化 | 更贴近 OrthoFinder 的「RBB 用 raw、MCL 用 norm」，但需要额外的 raw/norm 双权重通道，复杂度高 |

本方案选 **A**：Stage 1 直接重写初始网络的 `weight` 列为归一化值，之后所有下游逻辑（含基础过滤、折扣、Jaccard、MCL）都天然使用归一化权重，改动最小、行为最一致。

**D2：长度从哪里取？**

蛋白全长 `Lq`/`Lh` 当前未存于 `ProteinInfo` / `proteins.tsv` / `hits.tsv`。方案：

- Stage 1：从 `ProteinRecord.sequence` 计算 `len(sequence)`（Stage 1 已加载全部序列，无额外 I/O）；
- Stage 2：从 `intermediates/mappings/protein_sequences.faa` 计算一次（与 `offline_fitab_weight.py` 的 `load_lengths` 相同）。

建议在 Stage 1 拟合完成后，把「每个 protein_index 的长度」或「每对有向基因组对的 (a,b)」**持久化到中间产物**，供 Stage 2 复用，避免重复计算。

**D3：(a,b) 从哪里拟合、如何复用？**

- 拟合数据源 = **Stage 1 初始网络的 hits**（含 `makeup` 命中），它是全对全/小世界采样下最完整的一批命中；
- Stage 2 的跨 CC 边（代表边 + CC 对边）**复用同一套 (a,b)**（按对应有向基因组对查表）。

**D4：未覆盖基因组对的回退**

当 `k ≪ n-1`（小世界稀疏图）时，某些有向基因组对在初始网络中可能没有命中（无 (a,b)）。回退策略（按优先级）：

1. 若存在**全局拟合**（把所有对合并拟合一次），用它；
2. 否则回退固定 `(a=0.5, b=0.0)`；
3. 极端情况下保持 raw bitscore。

推荐实现第 2 项（固定回退），并记入 metrics（回退边数量）。

**D5：归一化后权重可能出现极小值**

归一化会改变权重量纲（不再是原始 bitscore 的几百几千，而是 ~0.1–10 的比值）。注意：

- `--min-weight`（cutoff 方法用，默认 0.2）的语义在归一化权重下会变化，需在文档/help 中说明；
- `cross_cc_weight_discount`（默认 0.01）继续作用于跨 CC 边，与归一化权重是**乘法叠加**，无冲突。

---

## 5. 详细实现步骤（逐文件）

### 5.1 参数层

**文件**：`nwnet/parameters.py`

1. 第 221 行 `choices` 增加 `"normalized_bitscore"`：

   ```python
   run.add_argument("--weighting", default="identity",
                    choices=["identity", "bitscore", "evalue", "normalized_bitscore"], ...)
   ```

2. 可选：为归一化增加独立开关/回退参数（默认即 OrthoFinder 行为，可不加）：
   - `--normalized-bitscore-min-hits`（默认 20）
   - `--normalized-bitscore-percentile`（默认 95）
   - `--normalized-bitscore-fallback-a` / `-b`（默认 0.5 / 0.0）
   （若暂不需要暴露，先写死常量在模块内，文档注明后续可参数化。）

### 5.2 Stage 1（初始网络）改动

**文件**：`nwnet/initial_network/pipeline.py`

关键函数：
- `parse_backend_hits`（在 `nwnet/alignment/hits.py`）当前用 `compute_weight` 逐条定权重；
- `write_initial_network_from_completed_hits`（第 297 行）写出初始网络 TSV；
- `write_initial_network`（第 357 行）是内存版写出。

**方案（两遍式后处理）**：

1. 当 `weighting == "normalized_bitscore"` 时，Stage 1 解析 hits 时**先把 weight 置为 raw bitscore**
   （即复用 `weighting="bitscore"` 的路径），保证初始网络先以 raw 权重落盘；
2. 初始网络写完后，调用新增的 `fit_and_rewrite_initial_network(...)`：
   - 读取初始网络 TSV 的 `(source, target, bitscore)`（bitscore 列仍在）；
   - 从 `ProteinRecord.sequence` 得到 `Lq`、`Lh`；
   - 按 `(source_genome, target_genome)` 分组 → 拟合 `(a,b)`；
   - **重写初始网络 TSV 的 `weight` 列** = `S / (10^b · (Lq·Lh)^a)`；
   - 把 `{(source_genome, target_genome): (a,b)}` 写入
     `intermediates/initial_network/normalization_params.json`；
   - 记录 metrics：拟合对数、回退对数、回退边数。

> 注意：`makeup` 命中通过 `merge_completed_hits(include_makeup=True)` 与
> `write_initial_network_from_completed_hits(include_makeup=True)` 进入初始网络，
> 因此**天然被同一套 (a,b) 覆盖**，无需单独处理（但需确认 makeup 命中也带 `bitscore` 列，
> 否则回退 raw）。

### 5.3 Stage 2（网络优化）改动

**文件**：`nwnet/network_optimization/pipeline.py`

基础过滤（GBR/RBH）已通过 §4.2 D1 的「方案 A」自动使用归一化权重（因为初始网络权重已被重写）。
剩下的改动是**跨 CC 边也要归一化**：

1. `run_pipeline` 开头：当 `weighting == "normalized_bitscore"` 时，加载
   `intermediates/initial_network/normalization_params.json` 得到 `ab_by_pair`，
   并加载蛋白长度（从 `parameters.sequence_fasta`，一次性构建 `dict[int, int]`）；
2. `run_representative_alignment`（第 269 行）与 `run_one_cc_pair_job`（第 477 行）中，
   解析 hits 后（`parse_indexed_backend_hits` 仍用 raw bitscore 作 weight），
   在写入前对每条 hit 的 `weight` 做归一化：
   - 用 hit 的 `(query_genome_index, subject_genome_index)` 查 `ab_by_pair` 得 `(a,b)`；
   - 用 `lengths[query]`、`lengths[subject]` 作 `Lq`、`Lh`；
   - `hit.weight = normalize_bitscore(hit.bitscore, Lq, Lh, a, b)`；
   - 查不到 `(a,b)` 时回退 `(0.5, 0.0)`（§4.2 D4）。

   更优雅的做法是把「归一化」封装成一个可传入的 `transform(hit) -> weight` 回调，
   在 `parse_indexed_backend_hits` 之后统一应用，避免在两处重复代码。

3. `make_alignment_parameters`（第 521 行）已把 `weighting` 写入 job 状态签名，
   因此 `normalized_bitscore` 会进入缓存键，切换 weighting 会自动失效旧缓存（无需额外处理，
   但需验证状态签名比较的是字符串且含 weighting）。

### 5.4 Stage 3（MCL）与 Stage 4

**无需改动**。Stage 3 读 `optimized_network.tsv` 的 `final_weight`，已经是归一化权重经
Jaccard 更新后的结果。

### 5.5 补充：`compute_weight` 的边界

`nwnet/alignment/hits.py` 的 `compute_weight` 仍保持「单条、无全局上下文」语义，
**不要**把归一化塞进它（因为归一化需要 per-pair 全局拟合）。`normalized_bitscore` 通过
「先按 bitscore 落盘、再后处理重写」实现，`compute_weight` 对 `normalized_bitscore` 输入
可抛异常或直接返回 bitscore（作为后处理前的临时值）。

---

## 6. 边界情况与回退策略汇总

| 情况 | 处理 |
|---|---|
| 某有向基因组对命中数 < 20 | 回退 `(a=0.5, b=0.0)`，记入 metrics |
| 某对无命中（k ≪ n-1 稀疏图） | 回退固定 `(a=0.5, b=0.0)`，或保持 raw（记入 metrics） |
| 蛋白长度缺失（无法从序列/FASTA 取到） | 该边保持 raw bitscore，记 warning |
| 跨 CC 边找不到对应 (a,b) | 同上回退固定值 |
| `evalue` 或 `bitscore` 为非正/非有限 | 归一化前检查，异常值回退 raw |
| 缓存命中（Stage 1/2 已有 hits.tsv） | 因 `weighting` 进入状态签名，切换后自动重算；后处理重写阶段需幂等 |

---

## 7. 验证方案

1. **单元测试**（新增 `tests/` 模块）：
   - `top_percentile_binning`：构造已知 Lf/S 数据，断言 bin 大小、top 95% 分位数截断正确；
   - `fit_per_pair`：构造「长蛋白偏高分」的合成数据，断言拟合出的 `a` 显著 > 0（捕获长度偏差）；
   - `normalize_bitscore`：手算 1–2 个值，断言公式正确。

2. **数值对齐测试**：用 `qfo_local/scripts/offline_fitab_weight.py` 在同一个基线
   （如 `run_full_2022_relaxed`）上跑出的 `(a,b)` 与权重，与新模块的 `fit_per_pair`/
   `normalize_bitscore` 结果逐值对比，误差 < 1e-6。

3. **端到端回归**：在 78 物种 QfO 数据上跑
   `--weighting normalized_bitscore`（relaxed 参数组），复现预期成绩
   （TreeFam-A TPR≈0.81 / PPV≈0.708，SwissTrees TPR≈0.751 / PPV≈0.696），
   与 raw bitscore 对照，确认精度提升方向一致。

4. **等价性检查**：确认 `--weighting bitscore` 与 `--weighting identity` 的既有结果
   在改动后**完全不变**（回归保护）。

---

## 8. 风险与注意事项

1. **归一化改变基础过滤的语义**（D1 方案 A）：GBR/RBH 的「best hit / 阈值」会基于归一化分数判定。
   这是已验证有效的方向，但与 OrthoFinder 的「RBB 用 raw、MCL 用 norm」略有差异；
   论文/文档中需如实说明。
2. **长度 I/O 成本**：Stage 1 计算长度、Stage 2 读 FASTA 算长度，需一次性缓存，避免 78 物种 × 百万蛋白的重复扫描。
3. **内存**：拟合阶段需按基因组对分组收集 hits。对于全对全（43M 条初始边），用流式+分对累加
   （只保留每对的 `(log10(Lf), log10(S))` 数组做 top-95% binning），避免把整张图载入内存。
4. **缓存失效**：确认 `weighting` 已进入 Stage 1/2 的 job 状态签名（`make_alignment_parameters`），
   否则切到 `normalized_bitscore` 会错误复用旧的 raw-weight hits。
5. **收益数据依赖**：在跨域数据（QfO）上有效；在近缘物种（如早前 Streptomyces）上可能无效甚至负收益，
   文档与 `--help` 需注明「适用于长度/进化距离差异大的多物种数据」。

---

## 9. 交付清单

- [ ] `nwnet/weighting/normalized_bitscore.py`（`fit_per_pair` / `normalize_bitscore` / `top_percentile_binning`）
- [ ] `nwnet/parameters.py`：`--weighting` 增加 `normalized_bitscore`（及可选回退参数）
- [ ] `nwnet/initial_network/pipeline.py`：两遍式后处理（拟合 + 重写初始网络权重 + 落盘 (a,b)）
- [ ] `nwnet/network_optimization/pipeline.py`：跨 CC 边（代表边 + CC 对边）复用 (a,b) 归一化
- [ ] `nwnet/alignment/hits.py`：`compute_weight` 对 `normalized_bitscore` 的边界处理
- [ ] 中间产物 `intermediates/initial_network/normalization_params.json` 的读写
- [ ] 单元测试 + 数值对齐测试
- [ ] 端到端回归（QfO 78 物种，relaxed 参数组）
- [ ] 文档：`--weighting` help 文本 + 用户指南补充「归一化 bitscore 的适用场景」
