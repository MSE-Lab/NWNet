# NWNet 边权重优化方案提议

## 背景

`architecture-and-adaptive-mcl-assessment.zh.md` 第十、十一、十二、十四章通过与 OrthoFinder2 的多轮实证对比，已经确认 NWNet 当前边权重方案（identity 或简单 bitscore）存在以下核心问题：

- **权重缺乏区分度**：权重呈连续弥散分布，核心同源边与弱同源/噪声边之间没有明显的数值分离，而 OrthoFinder2 的归一化 bit-score 呈"75%边集中在极窄高值区间 + 弱边长尾"的双峰/主体-噪声分离形态（第十章）。
- **单纯增加边数无法提升聚类质量**：无论是放宽 DIAMOND 敏感度/e-value（第十四章），还是直接使用 OrthoFinder 更多的真实边（第十章），只要权重缺乏区分度，边数增加本身不会带来 Core/严格单拷贝 OG 数量的提升，甚至会因为弱边被当作强边等权对待而导致过度合并（over-merging），使 Core/严格单拷贝 OG 数量下降。
- **GBR 过滤器"无 RBH 即清零"设计过于激进**：当一个蛋白与任何基因组都未形成严格 RBH 时，其全部边会被清零，而不是退化为更宽松的策略（第十二章）。
- **Jaccard 结构加权对叶子节点存在盲区**：叶子节点（度=1）的 Jaccard 值恒为 0，无法获得任何结构性权重提升；虽然实测显示 91.6% 的叶子节点最终落入规模匹配的小家族（符合预期），但仍有 2.78% 落入接近 Core 规模的大簇，存在弱边被误判为强同源信号、造成 OG 污染的风险。

用户明确要求：**下一步权重优化方案需要在方法论上与 OrthoFinder 的"序列长度归一化 bit-score"思路有本质区别**，以保持工作的独立性和创新性，避免简单替换/包装一个类似的归一化公式。

## 方案一：统计混合模型（Mixture Model）动态拟合"信号-噪声"边界

### 核心思路

将每个查询蛋白（或每个基因组对）的原始权重分布，视为"真实同源边（信号）"和"弱相似/噪声边"两个潜在成分的混合分布，用 EM 算法拟合一个双组分模型（如对数正态混合、Beta 混合等），输出每条边"属于真实同源边"的**后验概率**作为新权重。

### 与 OrthoFinder 的区别

- OrthoFinder 的归一化 bit-score 是**一次性的确定性变换**（基于序列长度/统计模型的固定公式）；
- 本方案是**统计推断范式**：不依赖比对长度、物种对的具体归一化公式，而是让数据本身"告诉"算法信号和噪声的分界在哪里，对不同基因组对的进化距离差异有一定自适应能力。

### 预期效果

理论上能自然产生第十章观察到的"权重呈双峰分离"效果，但达成路径与 OrthoFinder 完全不同。

### 风险与注意事项

- EM 拟合本身有计算成本，需要评估在数百万条边规模下的性能开销；
- 基因组对样本量不足（如比对边数很少）时 EM 可能不稳定收敛，需要设定合理的先验分布或采用分层拟合策略（如全局共享部分参数，只对个别参数按基因组对微调）；
- 需要设计针对"混合模型拟合质量"的诊断指标（如似然值、AIC/BIC），避免拟合出无意义的退化解。

## 方案二：基于排名（Rank-based）的权重体系

### 核心思路

抛弃原始分数（bit-score/identity）的绝对值，只使用每个蛋白的邻居排名信息：

- 对蛋白 A 的所有出边按权重排序，得到 A→每个目标的名次 `rank_A`；
- 反向同理得到 `rank_B`；
- 借鉴信息检索领域的"互惠排名融合"（Reciprocal Rank Fusion）思想，计算：

```
combined_score = 1 / (k + rank_A) + 1 / (k + rank_B)
```

其中 `k` 是一个平滑常数。

### 与 OrthoFinder 的区别

- 不需要知道"这个物种对整体应该多高分才算强"，因为排名是相对于该蛋白自身的比较分布计算的，天然对不同基因组对的整体相似度水平（进化距离、GC含量偏差等造成的系统性打分差异）不敏感；
- 方法论基础是排序统计，而非分数标定，与物种对归一化在机制上完全不同。

### 与现有机制的衔接

- 该思路天然衔接到 RBH 的思想（排名第一即为 RBH），可以看作是对现有 GBR/RBH 机制的一次"软化+排名化"升级：不是简单的二元判断（是否严格互为最佳），而是给出一个连续的、基于双向排名的置信度分数。

### 风险与注意事项

- 需要选定合适的平滑常数 `k`，并评估其对结果的敏感性；
- 对于出边数量差异极大的蛋白（如某些蛋白只有几条边，某些有上千条），排名的绝对含义不同，可能需要按出边总数做进一步的归一化调整。

## 方案三：改进的多阶（多跳）结构置信度，修复 Jaccard 的叶子节点盲区

### 核心思路

现有 `jaccard_update_by_connected_component`（`nwnet/network_optimization/graph_utils.py:123-155`）只计算 1 跳邻居的 Jaccard 系数，对叶子节点（度=1）完全失效（`jaccard` 恒为 0）。可以扩展为自适应跳数的结构置信度：

- 当 1 跳 Jaccard 因为度数过低（如=1）而失去区分意义时，回退到 **2 跳（邻居的邻居）** 计算结构重叠度；
- 或者引入**加权 Jaccard/Tanimoto 系数**：不只统计共同邻居的数量，还结合共同邻居对应边的权重，使低度数节点也能获得一定的结构验证信号，而不是完全空转。

### 与 OrthoFinder 的区别

- 这是对 NWNet 已有 Jaccard 组件的原创性延伸，不引入 OrthoFinder 的任何概念，方法论基础是图论中的结构相似性度量扩展。

### 直接解决的已知问题

- 本轮分析已实测确认：`test_ecoli_GBR_bitscore_k63` 的优化网络中共有 2,195 个叶子节点（0.72%），其中 91.6% 落入规模 ≤5 的小家族（符合预期），但仍有 **2.78%（61个）落入规模 ≥60（接近 Core 量级）的大簇**——这是弱边被误判为强同源信号、造成 OG 污染的潜在风险点，多跳/加权 Jaccard 有望通过引入更丰富的结构证据（而非直接放弃评估）来降低这类误判。

### 风险与注意事项

- 2 跳计算的时间/空间复杂度高于 1 跳，需要评估在大规模网络（百万级节点、千万级边）上的性能影响，可能需要限制 2 跳回退仅对低度数节点触发，而非全局启用；
- 需要设计对照实验，验证"多跳回退"是否确实降低了"叶子节点落入大簇"的比例，同时不能引入新的计算开销问题。

## 方案四：鲁棒统计量（中位数/MAD）做"每查询蛋白"局部异常值检测

### 核心思路

对每个查询蛋白的所有出边权重，计算中位数（Median）和绝对中位差（MAD, Median Absolute Deviation），将每条边的权重转换为"距该蛋白典型权重水平的鲁棒 z-score"：

```
robust_z = (weight - median) / (1.4826 * MAD)
```

用一个更柔和的阈值（如 `robust_z > -1`）决定是否保留该边，而不是 GBR 当前"无 RBH 即清零全部边"的一刀切策略。

### 与 OrthoFinder 的区别

- 这是经典的鲁棒统计技术（中位数/MAD 异常值检测），完全独立于物种对/序列长度归一化路线，不依赖任何跨基因组对的可比性假设，纯粹基于每个蛋白自身的边权重分布做局部判断。

### 直接解决的已知问题

- 第十二章已定位到 `filter_gbr`/`filter_gbr_from_file_iter`（`nwnet/network_optimization/base_filters.py:208-256, 263-`）中，当蛋白无 RBH 时阈值回退为 `best_outgoing + epsilon`，导致该蛋白**全部边被清零**——即使它拥有大量真实的强同源信号。本方案提供了一个连续、每个蛋白独立校准的置信度指标，可以在不引入"无RBH即清零"这种硬编码逻辑的前提下过滤掉真正的弱边/噪声边。

### 风险与注意事项

- 当某个蛋白的出边数量很少（如只有1~2条边）时，MAD 可能为 0 或统计意义不足，需要设计针对低样本量情况的回退策略（如回退到全局或同基因组组的 MAD 估计）；
- 需要通过实验确定合适的 `robust_z` 阈值，并验证该阈值在不同数据集/物种范围下的稳健性。

## 建议的验证与实施顺序

1. **优先验证方案四**（鲁棒统计量替换 GBR 的清零回退分支）——改动范围最小，只涉及 `base_filters.py` 中阈值计算逻辑，可以直接解决第十二章定位的"无 RBH 即清零"问题，且不依赖任何外部工具思路，实施成本低、验证周期短。
2. **其次验证方案三**（多跳/加权 Jaccard）——改动集中在 `graph_utils.py`，能同时改善本轮发现的叶子节点结构盲区和弱边误入大簇的风险，落地成本可控。
3. **方案一、二**（混合模型 / 排名融合）工作量更大，需要更完整的独立实验设计（包括对整体权重分布的重新校准、新的诊断指标），建议在方案三、四验证出实际效果、并进一步缩小与 OrthoFinder 的差距后，再作为更大的架构性升级来推进。这两个方向是真正能从方法论上区别于 OrthoFinder、且有潜力超越简单归一化效果的方向，但也需要更充分的对照实验（如先在子集/合成数据上验证，再全量跑真实数据集）来控制风险。

## 状态说明

- **方案四已实现并通过真实数据集验证（详见 `architecture-and-adaptive-mcl-assessment.zh.md` 第十五章）**：在 `nwnet/network_optimization/base_filters.py` 的 `filter_gbr`/`filter_gbr_from_file_iter` 中，将"无RBH即清零"回退分支替换为中位数/MAD鲁棒阈值。真实 `test_ecoli` 数据集（k=16, bitscore, GBR）对比结果：Unassigned -15.6%（8,174→6,897），Core +59、SoftCore +21、Shell +69 同步提升，严格单拷贝OG仅轻微下降1.1%（-22），运行时间基本无变化（+11s）。已新增单元测试 `test_gbr_retains_edges_for_query_without_rbh_using_robust_mad_threshold`，`tests/test_stage2_network_optimization.py` 全部通过。**建议采纳为默认策略**。
- **方案三已实现并通过真实数据集验证（详见 `architecture-and-adaptive-mcl-assessment.zh.md` 第十六章）**：在 `nwnet/network_optimization/graph_utils.py` 的 `_jaccard_update_edge_indexes` 中为度=1的叶子节点新增2跳邻居回退（`_build_two_hop_fallback_adjacency`），非叶子节点行为不变。真实数据集对比（在方案四基础上叠加）显示：Unassigned/Core/SoftCore不变（符合预期，Jaccard作用于GBR过滤之后），OG总数+76（8,741→8,817），叶子节点"落入接近Core规模大簇"的风险案例从111个(2.06%)降至95个(1.77%)，相对降低14.4%，落入小家族比例从77.6%升至79.0%，运行时间基本无变化。**建议采纳为默认策略**。
- **方案二已在独立分支 `rank_based_weight`（基于 `master`，不含方案三/四代码）实现，并已在真实 `test_ecoli` 数据集上完成对照实验，结果为负面**：新增 `--weighting rank` 选项，在 `nwnet/alignment/hits.py` 中新增 `apply_rank_based_weighting`，对每个查询蛋白按 bitscore 对其在目标基因组内的所有出边排名（`rank_forward`），并结合反向命中的排名（`rank_reverse`，若存在）计算 `combined_score = 1/(k+rank_forward) + 1/(k+rank_reverse)`（k 默认 60），无反向命中时退化为仅使用前向项；`nwnet/initial_network/pipeline.py` 中新增分支：当 `weighting="rank"` 时先合并全部已完成比对任务的命中到内存，整体重打分后再写出 `initial_protein_network.tsv`（其余权重策略仍保持原有的流式写出，不受影响）。新增单元测试 `test_apply_rank_based_weighting_uses_reciprocal_rank_fusion`、`test_initial_network_pipeline_supports_rank_weighting`，`tests/` 全部 70 项测试通过。
  - **对照实验（`--network-method GBR`，k=16，其余参数保持默认，与 `test_ecoli_GBR_bitscore` 基线完全对齐，仅将 `--weighting bitscore` 替换为 `--weighting rank`，k_smoothing 使用代码默认值 60）**：
    | 指标 | bitscore 基线 | rank（方案二） | 变化 |
    | --- | --- | --- | --- |
    | Unassigned genes | 8,174 | 11,787 | **+44.2%（大幅恶化）** |
    | Core OG | 2,506 | 2,404 | **-4.1%（恶化）** |
    | SoftCore OG | 345 | 345 | 0.0% |
    | Shell OG | 1,706 | 1,712 | +0.4% |
    | Cloud OG | 4,007 | 4,074 | +1.7% |
    | Orthogroups 总数 | 8,564 | 8,535 | -0.3% |
    | 严格单拷贝 OG | 1,977 | 1,940 | **-1.9%（恶化）** |
    | 总运行时间 | 约 12m | 12m 29s | 基本持平 |
  - **结论：方案二（基于排名的 RRF 权重）在真实数据集上效果为负，不建议采纳。** 推测原因：RRF 分数只反映"同一蛋白内部的相对名次"，丢弃了原始 bit-score 的绝对区分度信息——当某蛋白同时有大量弱相似边和强同源边时，排名靠前的弱边也会获得与真实同源边相近的高 `combined_score`（因为 `1/(k+rank)` 在 rank 较小时对绝对分数差异不敏感），这反而稀释了原本 bit-score 中"信号-噪声"的区分，导致更多蛋白因权重失真无法通过 GBR 阈值形成有效簇（Unassigned 大幅上升），同时部分本应聚合的 Core 同源边因排名冲突被拆散（Core、严格单拷贝 OG 双双下降）。
  - 该方案默认参数（k=60）下未观察到任何指标改善，暂不建议进一步调参验证，也不建议与方案三/四叠加使用。
- **方案一已在独立分支 `mixture_model`（基于 `master`，含方案三/四代码）实现，并已在真实 `test_ecoli` 数据集上完成对照实验，结果为好坏参半（喜忧参半）**：新增 `--weighting mixture` 选项。在 `nwnet/alignment/hits.py` 中新增 `apply_mixture_model_weighting`：按 `query_protein_index` 对该蛋白的全部出边分组，对每组的 `log(bitscore)` 用纯 Python 实现的 EM 算法拟合一个双组分高斯混合模型（`_fit_two_component_lognormal_em`，最多迭代 100 次，对数似然收敛容差 1e-6，方差下限 1e-3 防止退化解），取均值较大的组分为"信号"，输出每条边属于信号组分的**后验概率**作为新权重；单条边数量不足 5 条（`_MIXTURE_MIN_SAMPLES`）或分布退化（无法分成两个不同中心）时回退为 `weight=1.0`（视为唯一可用证据）。由于该权重依赖同一查询蛋白跨多个基因组对任务的全部出边，`nwnet/initial_network/pipeline.py` 中的 `run_pipeline` 新增分支：当 `weighting="mixture"` 时先用 `merge_completed_hits` 合并全部已完成比对任务的命中到内存，整体重打分后再用 `write_initial_network` 写出（其余权重策略仍保持原有的流式写出 `write_initial_network_from_completed_hits`，不受影响，与之前方案二的实现模式一致）。新增单元测试 `test_apply_mixture_model_weighting_separates_signal_from_noise`（验证合成的双峰 bitscore 分布能被正确分离为高/低后验概率两组）、`test_apply_mixture_model_weighting_falls_back_for_small_groups`（验证单条边回退为1.0）、`test_initial_network_pipeline_supports_mixture_weighting`（验证 pipeline 集成），`tests/test_stage1_initial_network.py` 全部通过（其余用例不受影响）。
  - **对照实验（`--network-method GBR`，k=16，其余参数保持默认，与 `test_ecoli_GBR_bitscore` 基线完全对齐，仅将 `--weighting bitscore` 替换为 `--weighting mixture`）**：
    | 指标 | bitscore 基线 | mixture（方案一） | 变化 |
    | --- | --- | --- | --- |
    | Unassigned genes | 8,174 | 7,718 | **-5.6%（改善）** |
    | Core OG | 2,506 | 2,411 | **-3.8%（恶化）** |
    | SoftCore OG | 345 | 435 | **+26.1%** |
    | Shell OG | 1,706 | 1,993 | **+16.8%** |
    | Cloud OG | 4,007 | 4,048 | +1.0% |
    | Orthogroups 总数 | 8,564 | 8,887 | +3.8% |
    | 严格单拷贝 OG | 1,977 | 1,895 | **-4.1%（恶化）** |
    | Stage 1（含比对）耗时 | 8m 15s | 9m 56s | 基本持平 |
  - **结论：方案一（EM双组分混合模型后验概率权重）效果好坏参半，尚不能判定为整体改善，暂不建议直接替代 bitscore 作为默认权重。** Unassigned genes 明显下降（-5.6%），说明混合模型对"孤立蛋白"确实提供了比纯 bitscore 更有效的信号，能把更多此前因权重不够而被判为噪声的边保留下来、纳入某个 OG；但同时 Core OG 与严格单拷贝 OG 均出现下降，且 SoftCore/Shell 大幅上升，说明有相当一部分原本应完整覆盖所有基因组（Core，>=99%覆盖度）的直系同源家族，在使用后验概率重新加权后覆盖度下降、跌入 SoftCore/Shell 区间——推测原因是后验概率是一个"挤压"到 [0,1] 区间的相对指标，对于某些进化距离较远、bitscore 分布本身单峰或双峰不够分离的基因组对，EM 拟合出的"信号"组分后验概率会显著低于其真实同源边应有的强度（尤其当该查询蛋白同时具有许多中等强度的真实旁系/直系同源边时，会被并入"噪声"组分），导致这些原本能通过 GBR 阈值的边权重降低、被判定为弱边，进而拆散了部分本应完整的 Core 家族。
  - **后续建议**：若要进一步验证方案一价值，可尝试（a）仅用后验概率作为 GBR 过滤的"是否保留边"依据（二元判断），而权重仍使用原始 bitscore；或（b）用后验概率对 bitscore 做惩罚性缩放（如 `weight = bitscore * posterior_signal` 而非直接用 `posterior_signal` 本身），保留原始分数的绝对区分度，避免完全丢弃 bitscore 的量级信息（该问题与方案二失败的原因类似：丢弃原始分数的绝对值容易破坏 Core 家族的完整性）。这两种改良方向尚未实现和验证。EM 拟合在 307,397 蛋白 / 921 万条边规模下性能可接受（Stage 1 整体耗时与 bitscore 基线基本持平）。
