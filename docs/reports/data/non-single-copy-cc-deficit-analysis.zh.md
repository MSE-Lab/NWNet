# 非单拷贝CC组 Core OG 缺失统计分析报告

- 数据来源：`test_ecoli_GBR` 数据集
- 明细数据：[`non_single_copy_cc_analysis.tsv`](./non_single_copy_cc_analysis.tsv)
- 图表目录：[`charts/`](./charts/)
- 分析日期：2026-09-03

## 1. 分析目的

在"非单拷贝"CC组（即未命中 `core_single_copy_override` 前置判断、需经过 Louvain模块度评估 + Adaptive MCL 精细聚类的CC）中，找出实际提取的 Core OG 数明显低于理论上限的案例，并定位造成这一现象的网络结构/算法根因，为后续可能的权重优化提供实证依据。

## 2. 数据口径

| 概念 | 定义 |
|---|---|
| "非单拷贝"CC | `mcl_action` 为 `default_inflation` 或 `adaptive_inflation` 的CC，共1,958个 |
| 理论Core OG候选 | 上述CC中 `genome_coverage_fraction >= 0.99` 的子集，共453个 |
| 可信子集 | 453个候选中 `single_copy_fraction >= 0.2` 的102个（排除高度多拷贝旁系同源家族，因其"理论Core OG数"指标在多拷贝场景下失真，详见附注） |
| `theoretical_core_og_count` | 至少99%的基因组都拥有≥k个拷贝的最大k值 |
| `actual_core_og_count` | 该CC拆分后真正达到≥99%基因组覆盖度的子簇数量 |
| `core_og_deficit` | 理论 - 实际，成功组=0，失败组>0 |

可信子集（n=102）分为：**成功组**（deficit=0，90个）与 **失败组**（deficit>0，12个）。

## 3. 核心统计结果

### 3.1 特征相关性（与 `core_og_deficit` 的皮尔逊相关系数，可信子集 n=102）

![相关性条形图](./charts/03_correlation_barchart.png)

| 特征 | 相关系数 | 方向 |
|---|---|---|
| **density（密度）** | **-0.624** | 密度越低，deficit越大 |
| **modularity（模块度）** | **+0.668** | 模块度越高，deficit越大 |
| inflation（实际使用值） | +0.554 | inflation越高，deficit越大 |
| protein_count | +0.365 | CC越大，deficit风险越高 |
| single_copy_fraction | -0.321 | 单拷贝比例越低，deficit越大 |
| max_copy_number_in_cc | +0.296 | 最大拷贝数越高，deficit越大 |
| community_count | -0.090 | 几乎无关 |

### 3.2 成功组 vs 失败组特征对比

![密度模块度箱线图](./charts/01_density_modularity_boxplot.png)

| 特征 | 成功组(n=90)均值/中位数 | 失败组(n=12)均值/中位数 |
|---|---|---|
| density | 0.446 / 0.464 | **0.198 / 0.158** |
| modularity | 0.278 / 0.269 | **0.499 / 0.538** |
| inflation | 1.24 / 1.20 | 1.36 / 1.38 |
| protein_count | 94.8 / 92 | 135.3 / 112.5 |
| single_copy_fraction | 0.577 / 0.586 | 0.357 / 0.320 |
| max_copy_number_in_cc | 2.5 / 2.0 | 5.0 / 3.0 |

`mcl_action` 分布：失败组12例中 **11例（92%）触发了 `adaptive_inflation`**（仅1例为`default_inflation`）；成功组90例中 `default_inflation` 占61例（68%）。

### 3.3 密度-模块度联合分布

![密度模块度散点图](./charts/02_density_vs_modularity_scatter.png)

失败案例（红色×）系统性地聚集在"**低密度 + 高模块度**"象限，与成功案例（蓝色圆点，多数密度较高、模块度低于阈值0.3）形成清晰分离。

### 3.4 Inflation 公式的放大效应

![inflation vs density](./charts/04_inflation_vs_density.png)

`adaptive_inflation` 公式为：

```
inflation = inflation_max - (inflation_max - inflation_min) * sqrt(density)
          = 1.5 - 0.3 * sqrt(density)          (inflation_min=1.2, inflation_max=1.5)
```

失败组平均密度0.198，代入公式得 `1.5 - 0.3*sqrt(0.198) ≈ 1.37`，与实测失败组inflation均值1.36高度吻合。**密度越低，该公式给出的inflation越接近上限（越激进），从数值上验证了失败案例的成因链条**。

### 3.5 分层验证：这一现象在全部453个CC中的普适性

![分层deficit率](./charts/05_deficit_rate_by_scf_group.png)

| 分组（按single_copy_fraction） | CC数 | 存在deficit的CC占比 |
|---|---|---|
| 低（<0.2，多为高度多拷贝旁系同源） | 351 | 75.5%（此比例受多拷贝场景下指标失真影响，不完全可信，见附注） |
| **中（0.2~0.6，可信子集主体）** | 57 | **19.3%** |
| 高（≥0.6，接近真单拷贝） | 45 | 2.2% |

呈现清晰的单调趋势：单拷贝比例越低（越偏向中等复杂网络），deficit发生率越高，但在真正的高单拷贝纯净家族（≥0.6）中问题很少见——说明问题集中出现在"中等复杂度"这一中间地带，恰好是Louvain模块度计算统计效力最弱、最容易受随机扰动影响的区间。

### 3.6 12个失败案例明细

![失败案例覆盖度](./charts/06_fail_cases_coverage.png)

| CC | protein | scf | density | modularity | inflation | 实际拆分数 | 最好子簇覆盖度 |
|---|---|---|---|---|---|---|---|
| 421 | 115 | 0.375 | 0.156 | 0.609 | 1.38 | 3 | **0.656（最差）** |
| 391 | 124 | 0.281 | 0.156 | 0.583 | 1.38 | 2 | 0.922 |
| 454 | 107 | 0.328 | 0.159 | 0.554 | 1.38 | 2 | 0.984 |
| 462 | 106 | 0.359 | 0.153 | 0.543 | 1.38 | 4 | 0.984 |
| 435 | 111 | 0.266 | 0.160 | 0.542 | 1.38 | 2 | 0.984 |
| 447 | 109 | 0.312 | 0.153 | 0.549 | 1.38 | 2 | 0.984 |
| 411 | 118 | 0.672 | 0.124 | 0.534 | 1.39 | 4 | 0.984 |
| 423 | 114 | 0.219 | 0.157 | 0.507 | 1.38 | 2 | 0.953 |
| 450 | 108 | 0.406 | 0.168 | 0.502 | 1.38 | 2 | 0.969 |
| 490 | 92 | 0.578 | 0.194 | 0.461 | 1.37 | 3 | 0.984 |
| 32 | 389 | 0.219 | 0.257 | 0.354 | 1.35 | 2 | 0.953 |
| 225 | 131 | 0.266 | 0.534 | 0.250 | 1.20 | 2 | 0.969（例外，密度偏高但仍被拆） |

除CC 225外，其余11例呈现高度一致的"低密度(0.12~0.26) + 中高模块度(0.46~0.61) + 高inflation(1.35~1.39)"共性特征。

## 4. 机制解释

对照源码 `nwnet/mcl/adaptive.py::decide_cc_action` 的判定链路：

1. Louvain 模块度 `q_value >= modularity_threshold(0.3)` → 触发 `adaptive_inflation` 分支；
2. 触发后的 inflation 由密度驱动公式计算：密度越低，inflation越接近上限（越激进）。

统计数据揭示的因果链：

> **CC本身较稀疏（低密度）→ 稀疏图更容易产生较高的Louvain模块度值（已知的图聚类统计偏差：节点少/边少时社区划分方差大）→ 触发`adaptive_inflation`分支 → 密度低又反过来使inflation公式给出更激进的高值 → 双重叠加，导致原本单拷贝比例中等、基因组覆盖度接近满值、应保持完整的家族被过度拆分为2~4个覆盖度均不达标的碎片**

密度与模块度这两个本应从不同角度独立评估"是否需要精细切分"的信号，在低密度CC上呈现出**同向耦合、相互强化**而非相互制衡的关系，这是当前 Adaptive MCL 参数化设计中的一个统计盲区，与此前《架构与Adaptive MCL评估报告》中"模块度是拓扑指标而非进化指标"的理论担忧在真实数据上互相印证。

## 5. 附注：多拷贝场景下 `theoretical_core_og_count` 指标的局限性

对于 `single_copy_fraction < 0.2` 的351个CC（多为IS转座子等高度扩张的旁系同源大家族，`max_copy_number_in_cc` 可达10~74），`theoretical_core_og_count` 的计算公式（"至少99%基因组拥有≥k拷贝"）会机械推算出很大的k值，但这**并不代表这些拷贝天然对应k个独立的直系同源关系**——多拷贝旁系同源基因的谱系关系远比"每个基因组各拿1份配对"复杂。因此本报告的核心结论主要基于 `single_copy_fraction >= 0.2` 的102个"可信子集"，351个低单拷贝比例CC的deficit数值仅供参考，不建议直接采信。

## 6. 结论

统计证据清晰指向：**低密度（稀疏）CC在"模块度阈值判定 + 密度驱动的inflation公式"这套组合逻辑下，系统性地更容易被判定为"需要强力拆分"，而这批CC恰恰是单拷贝比例中等、基因组覆盖度接近满值、本应被保留为单一Core OG的家族**。这一发现为"非单拷贝CC网络结构导致Adaptive MCL效果不佳"的猜想提供了具体、可复现的量化证据，可作为后续权重优化方案讨论的实证基础。
