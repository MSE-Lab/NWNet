# 多个 OrthoFinder Core OG 对应同一个 NWNet Core OG：来源 CC 及网络特征分析

## 分析目标
在 `comparison_report.md` 的第二步比较中，OrthoFinder 的多个 Core OG 会被"最佳匹配"到同一个 NWNet Core OG
（即 NWNet 把这些基因家族合并进了一个更大的 OG）。本分析定位这些 NWNet Core OG 分别来自
`test_ecoli_GBR_bitscore` 的哪个连通分量（CC），并汇总该 CC 在 adaptive MCL 阶段的网络特征
（蛋白数、边数、密度 density、Louvain 模块度 modularity、社区数 community_count、MCL 处理方式 mcl_action）。

- OG 匹配口径：与当前 `compare_core_ogs.py` 一致，重叠比例 >= 90% 视为匹配。
- "多重匹配"定义：>=2 个 OrthoFinder Core OG 匹配到同一个 NWNet Core OG。

## 总体规模
- 满足"多重匹配"条件的 NWNet Core OG：**249 个**（占 2506 个 NWNet Core OG 的约 9.9%）。
- 这 249 个 OG 分布在 **238 个不同的 CC** 中（少数 CC 贡献了 1 个以上多重匹配 OG，如 cc_id=7 贡献 3 个）。
- 平均每个 NWNet OG 被 **2.43 个**（中位数 2 个，最多 9 个，如 `OG0000000` 被 9 个 OrthoFinder Core OG 匹配）OrthoFinder Core OG 匹配。

## 网络特征对比（多重匹配 CC vs 全部大型 CC 基线）

| 指标 | 多重匹配涉及的 CC（n=249行/238个CC） | 全部大型 CC 基线（protein_count>=10，n=4245） |
|---|---|---|
| density（均值 / 中位数） | 0.322 / 0.351 | 0.307 / 0.307 |
| modularity（均值 / 中位数） | **0.390 / 0.378** | 0.183 / 0.000 |
| community_count（均值 / 中位数） | 5.57 / 6 | — |
| mcl_action 分布 | adaptive_inflation 195 个（78%）/ default_inflation 54 个（22%） | — |

**核心发现：这些 CC 的密度（density）与全体大型 CC 基线基本相当，但模块度（modularity）明显偏高**
（均值 0.39 vs 基线 0.18，中位数 0.38 vs 0.0）。也就是说，这些"被 OrthoFinder 拆成多份"的基因家族
所在的 CC，在网络拓扑上本身就存在**清晰可分的多个子群（community）结构**（Louvain 检测到平均 5.6 个
社区），并非单纯"边密集、难以分割"的一大团。

绝大多数（78%）这类 CC 在 adaptive MCL 中被判定为 `adaptive_inflation`（即系统已经识别到需要调高
inflation 参数来尝试细分），但最终产出的 OG 仍然把这些"结构上可分"的子群合并在了一起——说明对于这批
CC，现有的 adaptive inflation 调参策略未能充分拆分出与 OrthoFinder 粒度相当的子簇。

## 什么决定了"被匹配次数"的多少？

对 249 个多重匹配 OG 做相关性分析（`matched_of_core_og_count` vs 各网络特征）：

| 变量 | 与匹配次数的相关系数 |
|---|---|
| protein_count（OG 大小） | **0.55**（中等正相关） |
| density | -0.18（弱负相关） |
| modularity | 0.01（几乎无关） |
| community_count | 0.03（几乎无关） |

结论：**被多个 OrthoFinder Core OG 匹配的次数，主要与该 NWNet OG 本身的规模（蛋白数）有关**——OG 越大，
越有可能同时覆盖 OrthoFinder 拆分出的多个小 OG；而与该 CC 的密度、模块度、社区数等结构特征关系较弱。
换句话说，"合并"这个现象普遍存在于各种模块度/密度水平的 CC 中，只是大 OG 因为"体量大"，被匹配到的次数
自然也更多，这更像是统计上的规模效应，而非某一类特定网络结构（如高模块度）CC 才会出现的问题。

不过换个角度看，多重匹配 CC 组的**平均模块度（0.39）显著高于全体基线（0.18）**这一事实仍然值得关注：
它说明"多对一"现象确实更倾向于发生在**本身就有清晰社群结构、理应被细分**的 CC 上——只是在这一群体内部，
"细分程度"（匹配次数）本身不再依赖模块度高低，而是取决于 OG 有多大。

## 输出文件
- `multi_match_nw_core_ogs.tsv`：249 个多重匹配 NWNet Core OG 的明细（所属 CC、OrthoFinder 匹配 OG 列表、
  该 CC 的 protein_count/edge_count/density/modularity/community_count/mcl_action）。
- `analyze_multi_match_ccs.py`：生成上表的分析脚本（复用 `compare_core_ogs.py` 中的匹配口径，并通过
  重新扫描 `intermediates/network_optimization/optimized_network.tsv` 做并查集，还原每个蛋白所属的 CC）。
