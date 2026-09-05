# NWNet vs OrthoFinder Core OG 比较报告

- Core 判定口径：存在覆盖率 >= 99%（与 NWNet Summary.txt 一致）
- OG 匹配口径：一方 OG 中 >= 90% 的序列落在对方同一个 OG 中，视为匹配
- 基因组数：64

## 总体规模
- NWNet Core OG 数量：2506
- OrthoFinder Core OG 数量：2944

## 第一步：NWNet 的 Core OG 是否都在 OrthoFinder 的 Core OG 中
- 匹配到 OrthoFinder Core OG：2073 个
- 匹配到 OrthoFinder 非 Core OG（说明 NWNet 认为核心，但 OrthoFinder 判定覆盖率不足或拆分了）：0 个
- 未在 OrthoFinder 中找到 >= 90% 重叠的对应 OG：433 个
- 结论：NWNet Core OG 中有 2073/2506 （82.7%）也被 OrthoFinder 判定为 Core OG。

## 第二步：OrthoFinder 找到而 NWNet 未找到的 Core OG
- OrthoFinder Core OG 中，能对应到 NWNet Core OG 的：2856 个
- OrthoFinder 独有（NWNet 未能识别为 Core）的 Core OG：88 个

## 第三步：OrthoFinder 独有 Core OG 涉及序列，在 NWNet 中的归属情况
| 归属状态 | 序列条数 | 说明 |
|---|---|---|
| in_nwnet_softcore_og | 4137 | 该序列被 NWNet 归入 SoftCore OG（覆盖率 95%~99%，接近但未达 Core 标准） |
| in_nwnet_shell_og | 1462 | 该序列被 NWNet 归入 Shell OG（覆盖率 15%~95%，说明 NWNet 把该基因家族拆分成了多个小 OG） |
| in_nwnet_core_og | 620 | 该序列实际也在 NWNet 的某个 Core OG 中（说明该 OG 只是部分重叠未达匹配阈值，并非真正遗漏） |
| in_nwnet_cloud_og | 198 | 该序列被 NWNet 归入 Cloud OG（覆盖率 <15%，说明该家族在 NWNet 中被严重拆散） |
| unassigned_in_nwnet | 149 | 该序列在 NWNet 中未被聚类，属于 Unassigned |

## 输出文件说明
- `nwnet_core_ogs/<OG_ID>.txt`：NWNet 每个 Core OG 的序列 ID 清单
- `orthofinder_core_ogs/<OG_ID>.txt`：OrthoFinder 每个 Core OG 的序列 ID 清单
- `nwnet_core_og_members.tsv` / `orthofinder_core_og_members.tsv`：Core OG 汇总表
- `nwnet_core_vs_orthofinder_match.tsv`：NWNet 每个 Core OG 在 OrthoFinder 中的最佳匹配及状态明细
- `unmatched_of_core_gene_status.tsv`：OrthoFinder 独有 Core OG 所涉及的每条序列，在 NWNet 中的具体归属明细
- `of_core_nw_core_cc_table.tsv`：OrthoFinder Core OG -> NWNet Core OG -> CC 三级对应表（2856 行），
  含每个 NWNet Core OG 所属 CC 的网络特征（density/modularity/community_count/mcl_action），供 Cytoscape 查看
- `cc_ids_for_cytoscape.txt`：上表涉及到的全部 cc_id 清单（2360 个），对应
  `test_ecoli_GBR_bitscore/intermediates/mcl/adaptive_cc_edges/cc_{cc_id:05d}.abc` 边文件，可直接导入 Cytoscape
- `build_of_nw_cc_table.py`：生成上述两个文件的脚本
