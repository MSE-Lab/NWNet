#!/usr/bin/env python3
"""
整理一张 OrthoFinder Core OG -> NWNet Core OG -> CC 的三级对应表，
供 Cytoscape 导入查看这些 CC 的网络结构。

匹配口径：与 compare_core_ogs.py 一致（Core 覆盖率>=99%，OG 重叠比例>=MATCH_THRESHOLD 即 90%）。
仅保留"OrthoFinder Core OG 匹配到某个 NWNet Core OG"的行（对应 comparison_report.md 第二步中
`of_core_matched_to_nw_core` 的全部 2856 个 OrthoFinder Core OG，而不仅是其中"多对一"的子集）。

输出：
  - og_compare/of_core_nw_core_cc_table.tsv
      列：of_core_og, of_og_size, overlap_count, overlap_ratio,
          nw_core_og, nw_og_size, matched_of_core_og_count,
          cc_id, protein_count, edge_count, density, modularity, community_count, mcl_action
  - og_compare/cc_ids_for_cytoscape.txt
      涉及到的所有 cc_id 清单（去重，每行一个），方便按 cc_XXXXX.abc 找到对应的边文件导入 Cytoscape
"""

from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path

from compare_core_ogs import (
    NWNET_DIR,
    OF_DIR,
    MATCH_THRESHOLD,
    load_gene_counts,
    compute_core_ogs,
    load_nwnet_members,
    load_orthofinder_members,
    build_gene_to_og,
)
from analyze_multi_match_ccs import (
    OPTIMIZED_NETWORK,
    PROTEINS_TSV,
    ADAPTIVE_CC_METRICS,
    build_node_to_cc,
    load_protein_id_to_index,
    load_cc_metrics,
)

OUT_DIR = Path(__file__).resolve().parent


def main() -> None:
    print("加载 GeneCount / Core OG 集合 ...")
    nw_genomes, nw_counts = load_gene_counts(NWNET_DIR / "Orthogroups.GeneCount.tsv")
    of_genomes, of_counts = load_gene_counts(OF_DIR / "Orthogroups.GeneCount.tsv")
    assert nw_genomes == of_genomes

    nw_core_ids = compute_core_ogs(nw_genomes, nw_counts)
    of_core_ids = compute_core_ogs(of_genomes, of_counts)

    print("加载成员列表 ...")
    nw_members = load_nwnet_members(NWNET_DIR / "Orthogroups.txt")
    of_members = load_orthofinder_members(OF_DIR / "Orthogroups.tsv")
    nw_gene_to_og_all = build_gene_to_og(nw_members)

    print(f"OrthoFinder Core OG -> NWNet OG 最佳匹配（重叠阈值 {MATCH_THRESHOLD:.0%}）...")
    of_to_nw_core: dict[str, tuple[str, int]] = {}
    nw_hit_count: dict[str, int] = defaultdict(int)
    for og_id in sorted(of_core_ids):
        genes = of_members.get(og_id, [])
        if not genes:
            continue
        vote: dict[str, int] = defaultdict(int)
        for g in genes:
            t = nw_gene_to_og_all.get(g)
            if t:
                vote[t] += 1
        if not vote:
            continue
        best_nw_og, overlap = max(vote.items(), key=lambda kv: kv[1])
        ratio = overlap / len(genes)
        if ratio >= MATCH_THRESHOLD and best_nw_og in nw_core_ids:
            of_to_nw_core[og_id] = (best_nw_og, overlap)
            nw_hit_count[best_nw_og] += 1

    print(f"匹配成功的 OrthoFinder Core OG：{len(of_to_nw_core)} 个，"
          f"涉及不同的 NWNet Core OG：{len(nw_hit_count)} 个")

    print("扫描 adaptive MCL 输入网络，计算 protein_index -> cc_id 映射（可能耗时较长）...")
    node_to_cc = build_node_to_cc(OPTIMIZED_NETWORK)
    protein_id_to_index = load_protein_id_to_index(PROTEINS_TSV)
    cc_metrics = load_cc_metrics(ADAPTIVE_CC_METRICS)

    # 每个 NWNet Core OG 所属的主 CC（取该 OG 成员命中最多的 CC）
    nw_og_to_cc: dict[str, int | None] = {}
    for nw_og in nw_hit_count:
        genes = nw_members.get(nw_og, [])
        cc_votes: dict[int, int] = defaultdict(int)
        for g in genes:
            idx = protein_id_to_index.get(g)
            if idx is None:
                continue
            cc_id = node_to_cc.get(idx)
            if cc_id is not None:
                cc_votes[cc_id] += 1
        nw_og_to_cc[nw_og] = max(cc_votes.items(), key=lambda kv: kv[1])[0] if cc_votes else None

    rows = []
    for of_og in sorted(of_to_nw_core, key=lambda og: og):
        nw_og, overlap = of_to_nw_core[of_og]
        of_size = len(of_members.get(of_og, []))
        cc_id = nw_og_to_cc.get(nw_og)
        metrics = cc_metrics.get(cc_id, {}) if cc_id is not None else {}
        rows.append(
            {
                "of_core_og": of_og,
                "of_og_size": of_size,
                "overlap_count": overlap,
                "overlap_ratio": f"{overlap / of_size:.4f}" if of_size else "0",
                "nw_core_og": nw_og,
                "nw_og_size": len(nw_members.get(nw_og, [])),
                "matched_of_core_og_count": nw_hit_count[nw_og],
                "cc_id": cc_id if cc_id is not None else "-",
                "protein_count": metrics.get("protein_count", "-"),
                "edge_count": metrics.get("edge_count", "-"),
                "density": metrics.get("density", "-"),
                "modularity": metrics.get("modularity", "-"),
                "community_count": metrics.get("community_count", "-"),
                "mcl_action": metrics.get("mcl_action", "-"),
            }
        )

    out_path = OUT_DIR / "of_core_nw_core_cc_table.tsv"
    fieldnames = list(rows[0].keys()) if rows else []
    with out_path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    print(f"已写入：{out_path}（{len(rows)} 行）")

    distinct_cc_ids = sorted({r["cc_id"] for r in rows if r["cc_id"] != "-"}, key=lambda x: int(x))
    cc_list_path = OUT_DIR / "cc_ids_for_cytoscape.txt"
    cc_list_path.write_text("\n".join(str(cc) for cc in distinct_cc_ids) + "\n")
    print(f"已写入：{cc_list_path}（{len(distinct_cc_ids)} 个不同的 cc_id）")
    print("提示：每个 cc_id 对应的边文件在")
    print("  test_ecoli_GBR_bitscore/intermediates/mcl/adaptive_cc_edges/cc_{cc_id:05d}.abc")
    print("（三列：source_protein_index, target_protein_index, weight），可直接在 Cytoscape 中")
    print("Import Network From File 导入查看拓扑结构。")


if __name__ == "__main__":
    main()
