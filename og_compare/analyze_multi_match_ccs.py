#!/usr/bin/env python3
"""
针对"多个 OrthoFinder Core OG 对应同一个 NWNet Core OG"的情况，
定位这些 NWNet Core OG 分别来自哪个连通分量（CC），并汇报该 CC 的网络特征
（蛋白数、边数、密度、模块度等，来自 test_ecoli_GBR_bitscore 的 adaptive MCL 阶段）。

依赖 og_compare/compare_core_ogs.py 中的解析函数，复用同一套 Core 判定
（覆盖率>=99%）和 OG 匹配口径（重叠比例>=90%，即当前脚本里的 MATCH_THRESHOLD）。

输出：
  - og_compare/multi_match_nw_core_ogs.tsv  多重匹配的 NWNet Core OG 明细
      （nw_og, matched_of_og_count, matched_of_ogs, cc_id, protein_count,
        edge_count, density, modularity, community_count, mcl_action）
  - 在标准输出打印简要汇总
"""

from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path

from compare_core_ogs import (
    BASE_DIR,
    NWNET_DIR,
    OF_DIR,
    MATCH_THRESHOLD,
    load_gene_counts,
    compute_core_ogs,
    load_nwnet_members,
    load_orthofinder_members,
    build_gene_to_og,
)

OUT_DIR = Path(__file__).resolve().parent
OPTIMIZED_NETWORK = NWNET_DIR.parent / "intermediates" / "network_optimization" / "optimized_network.tsv"
PROTEINS_TSV = NWNET_DIR.parent / "intermediates" / "mappings" / "proteins.tsv"
ADAPTIVE_CC_METRICS = NWNET_DIR.parent / "intermediates" / "mcl" / "metrics" / "adaptive_cc_metrics.tsv"


def build_node_to_cc(edge_path: Path) -> dict[int, int]:
    """对 adaptive MCL 的输入网络做并查集连通分量划分，返回 protein_index -> cc_id。

    cc_id 的编号规则与 nwnet/mcl/pipeline.py::scan_adaptive_components 一致：
    按分量大小降序（并列时按最小节点编号升序）分配 0..N-1。
    """
    parent: dict[int, int] = {}
    size: dict[int, int] = {}

    def find(node: int) -> int:
        root = node
        while parent[root] != root:
            root = parent[root]
        while parent[node] != root:
            parent[node], node = root, parent[node]
        return root

    def add(node: int) -> None:
        if node not in parent:
            parent[node] = node
            size[node] = 1

    def union(a: int, b: int) -> None:
        ra, rb = find(a), find(b)
        if ra == rb:
            return
        if size[ra] < size[rb]:
            ra, rb = rb, ra
        parent[rb] = ra
        size[ra] += size[rb]

    with edge_path.open() as fh:
        reader = csv.reader(fh, delimiter="\t")
        next(reader, None)  # header
        for row in reader:
            if not row:
                continue
            a, b = int(row[0]), int(row[1])
            add(a)
            add(b)
            union(a, b)

    components: dict[int, set[int]] = defaultdict(set)
    for node in parent:
        components[find(node)].add(node)
    ordered = sorted(components.values(), key=lambda comp: (-len(comp), min(comp)))

    node_to_cc: dict[int, int] = {}
    for cc_id, comp in enumerate(ordered):
        for node in comp:
            node_to_cc[node] = cc_id
    return node_to_cc


def load_protein_id_to_index(path: Path) -> dict[str, int]:
    mapping: dict[str, int] = {}
    with path.open() as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader)
        idx_col = header.index("protein_index")
        id_col = header.index("protein_id")
        for row in reader:
            mapping[row[id_col]] = int(row[idx_col])
    return mapping


def load_cc_metrics(path: Path) -> dict[int, dict[str, str]]:
    metrics: dict[int, dict[str, str]] = {}
    with path.open() as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            metrics[int(row["cc_id"])] = row
    return metrics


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
    target_counter: dict[str, list[str]] = defaultdict(list)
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
            target_counter[best_nw_og].append(og_id)

    multi_match = {nw_og: of_ogs for nw_og, of_ogs in target_counter.items() if len(of_ogs) >= 2}
    print(f"多重匹配的 NWNet Core OG 数量：{len(multi_match)}")

    print("扫描 adaptive MCL 输入网络，计算 protein_index -> cc_id 映射（可能耗时较长）...")
    node_to_cc = build_node_to_cc(OPTIMIZED_NETWORK)
    protein_id_to_index = load_protein_id_to_index(PROTEINS_TSV)
    cc_metrics = load_cc_metrics(ADAPTIVE_CC_METRICS)

    rows = []
    cc_id_counter: dict[int, int] = defaultdict(int)
    for nw_og in sorted(multi_match, key=lambda og: -len(multi_match[og])):
        genes = nw_members.get(nw_og, [])
        cc_votes: dict[int, int] = defaultdict(int)
        for g in genes:
            idx = protein_id_to_index.get(g)
            if idx is None:
                continue
            cc_id = node_to_cc.get(idx)
            if cc_id is not None:
                cc_votes[cc_id] += 1
        if cc_votes:
            cc_id, _ = max(cc_votes.items(), key=lambda kv: kv[1])
            distinct_cc = len(cc_votes)
        else:
            cc_id, distinct_cc = None, 0
        cc_id_counter[cc_id if cc_id is not None else -1] += 1
        metrics = cc_metrics.get(cc_id, {}) if cc_id is not None else {}
        rows.append(
            {
                "nw_core_og": nw_og,
                "nw_og_size": len(genes),
                "matched_of_core_og_count": len(multi_match[nw_og]),
                "matched_of_core_ogs": ",".join(multi_match[nw_og]),
                "cc_id": cc_id if cc_id is not None else "-",
                "distinct_cc_hit": distinct_cc,
                "protein_count": metrics.get("protein_count", "-"),
                "edge_count": metrics.get("edge_count", "-"),
                "density": metrics.get("density", "-"),
                "modularity": metrics.get("modularity", "-"),
                "community_count": metrics.get("community_count", "-"),
                "mcl_action": metrics.get("mcl_action", "-"),
            }
        )

    out_path = OUT_DIR / "multi_match_nw_core_ogs.tsv"
    fieldnames = list(rows[0].keys()) if rows else []
    with out_path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    print(f"已写入：{out_path}")
    print(f"多重匹配 NWNet Core OG 涉及的不同 CC 数量：{len({r['cc_id'] for r in rows})}")

    # 简要统计：不同 CC 上的多重匹配 OG 数量、平均密度/模块度
    by_cc: dict[str, list[dict[str, str]]] = defaultdict(list)
    for r in rows:
        by_cc[str(r["cc_id"])].append(r)
    print("\ncc_id\tOG数\t平均density\t平均modularity\tprotein_count\tedge_count\tmcl_action")
    for cc_id, items in sorted(by_cc.items(), key=lambda kv: -len(kv[1])):
        densities = [float(i["density"]) for i in items if i["density"] not in ("-", None)]
        mods = [float(i["modularity"]) for i in items if i["modularity"] not in ("-", None)]
        avg_d = sum(densities) / len(densities) if densities else float("nan")
        avg_m = sum(mods) / len(mods) if mods else float("nan")
        sample = items[0]
        print(
            f"{cc_id}\t{len(items)}\t{avg_d:.6g}\t{avg_m:.6g}\t{sample['protein_count']}\t{sample['edge_count']}\t{sample['mcl_action']}"
        )


if __name__ == "__main__":
    main()
