#!/usr/bin/env python3
"""
比较 NWNet (test_ecoli_GBR_bitscore) 与 OrthoFinder (orthofinder_wd) 结果中的 Core OG。

Core OG 判定口径：存在覆盖率（有 >=1 个拷贝的基因组数 / 总基因组数）>= 99%，
与 nwnet/orthogroups/summary.py 中 classify_presence 的 "Core" 定义一致。

输出文件（均写入本目录 og_compare/）：
  - nwnet_core_ogs/<OG_ID>.txt              NWNet 每个 Core OG 的序列 ID 清单
  - orthofinder_core_ogs/<OG_ID>.txt        OrthoFinder 每个 Core OG 的序列 ID 清单
  - nwnet_core_og_members.tsv               NWNet Core OG 汇总表（OG -> 序列列表）
  - orthofinder_core_og_members.tsv         OrthoFinder Core OG 汇总表
  - comparison_report.md                    比较分析报告（Markdown）
  - unmatched_of_core_gene_status.tsv       OrthoFinder 独有 Core OG 涉及序列在 NWNet 中的归属明细
"""

from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent.parent
NWNET_DIR = BASE_DIR / "test_ecoli_GBR_bitscore" / "Orthogroups"
OF_DIR = BASE_DIR / "orthofinder_wd" / "Results_Aug28" / "Orthogroups"
OUT_DIR = Path(__file__).resolve().parent

CORE_THRESHOLD = 0.99
# 判定"部分匹配"命中的最低比例：一个 OG 的成员中，落在同一个对方 OG 里的比例达到此值即视为匹配
MATCH_THRESHOLD = 0.9


def load_gene_counts(path: Path) -> tuple[list[str], dict[str, dict[str, int]]]:
    """读取 Orthogroups.GeneCount.tsv，返回 (基因组名列表, {OG: {genome: count}})"""
    with path.open() as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader)
        genomes = header[1:-1]  # 去掉首列 Orthogroup 和末列 Total
        counts: dict[str, dict[str, int]] = {}
        for row in reader:
            og_id = row[0]
            per_genome = {genomes[i]: int(row[i + 1]) for i in range(len(genomes))}
            counts[og_id] = per_genome
    return genomes, counts


def compute_core_ogs(genomes: list[str], counts: dict[str, dict[str, int]]) -> set[str]:
    total = len(genomes)
    core = set()
    for og_id, per_genome in counts.items():
        present = sum(1 for c in per_genome.values() if c > 0)
        if present / total >= CORE_THRESHOLD:
            core.add(og_id)
    return core


def load_nwnet_members(path: Path) -> dict[str, list[str]]:
    """解析 Orthogroups.txt: 'OG0000000: gene1 gene2 ...'"""
    members: dict[str, list[str]] = {}
    with path.open() as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            og_id, rest = line.split(":", 1)
            genes = rest.split()
            members[og_id.strip()] = genes
    return members


def load_orthofinder_members(path: Path) -> dict[str, list[str]]:
    """解析 Orthogroups.tsv: 制表符分隔基因组列，组内逗号分隔基因"""
    members: dict[str, list[str]] = {}
    with path.open() as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader)
        for row in reader:
            og_id = row[0]
            genes: list[str] = []
            for cell in row[1:]:
                cell = cell.strip()
                if not cell:
                    continue
                genes.extend(g.strip() for g in cell.split(",") if g.strip())
            members[og_id] = genes
    return members


def write_og_files(members: dict[str, list[str]], core_ids: set[str], out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    for og_id in sorted(core_ids):
        genes = members.get(og_id, [])
        (out_dir / f"{og_id}.txt").write_text("\n".join(genes) + "\n")


def write_summary_tsv(members: dict[str, list[str]], core_ids: set[str], out_path: Path) -> None:
    with out_path.open("w") as fh:
        fh.write("Orthogroup\tGeneCount\tGenes\n")
        for og_id in sorted(core_ids):
            genes = members.get(og_id, [])
            fh.write(f"{og_id}\t{len(genes)}\t{','.join(genes)}\n")


def build_gene_to_og(members: dict[str, list[str]], og_ids: set[str] | None = None) -> dict[str, str]:
    gene_to_og: dict[str, str] = {}
    ids = og_ids if og_ids is not None else members.keys()
    for og_id in ids:
        for gene in members.get(og_id, []):
            gene_to_og[gene] = og_id
    return gene_to_og


def load_unassigned(path: Path) -> set[str]:
    if not path.exists():
        return set()
    with path.open() as fh:
        return {line.strip() for line in fh if line.strip()}


def main() -> None:
    # 1. 读取 GeneCount 并计算 Core OG 集合
    nw_genomes, nw_counts = load_gene_counts(NWNET_DIR / "Orthogroups.GeneCount.tsv")
    of_genomes, of_counts = load_gene_counts(OF_DIR / "Orthogroups.GeneCount.tsv")
    assert nw_genomes == of_genomes, "两边基因组列表不一致，无法直接比较！"

    nw_core_ids = compute_core_ogs(nw_genomes, nw_counts)
    of_core_ids = compute_core_ogs(of_genomes, of_counts)

    # 2. 读取成员列表
    nw_members = load_nwnet_members(NWNET_DIR / "Orthogroups.txt")
    of_members = load_orthofinder_members(OF_DIR / "Orthogroups.tsv")

    # 3. 输出每个 Core OG 的序列清单
    write_og_files(nw_members, nw_core_ids, OUT_DIR / "nwnet_core_ogs")
    write_og_files(of_members, of_core_ids, OUT_DIR / "orthofinder_core_ogs")
    write_summary_tsv(nw_members, nw_core_ids, OUT_DIR / "nwnet_core_og_members.tsv")
    write_summary_tsv(of_members, of_core_ids, OUT_DIR / "orthofinder_core_og_members.tsv")

    # 4. 建立 gene -> OG 的映射（全量 OG，不仅限于 Core），用于跨库查找
    nw_gene_to_og_all = build_gene_to_og(nw_members)
    of_gene_to_og_all = build_gene_to_og(of_members)
    nw_unassigned = load_unassigned(NWNET_DIR / "UnassignedGenes.txt")

    # 5. 第一步：NWNet 的每个 Core OG，在 OrthoFinder 里找最佳匹配 OG（按序列重叠数）
    nw_to_of_matches: dict[str, tuple[str | None, int, int]] = {}
    # value: (best_of_og, overlap_count, nw_og_size)
    for og_id in sorted(nw_core_ids):
        genes = nw_members.get(og_id, [])
        vote: dict[str, int] = defaultdict(int)
        for g in genes:
            of_og = of_gene_to_og_all.get(g)
            if of_og:
                vote[of_og] += 1
        if vote:
            best_of_og, overlap = max(vote.items(), key=lambda kv: kv[1])
        else:
            best_of_og, overlap = None, 0
        nw_to_of_matches[og_id] = (best_of_og, overlap, len(genes))

    matched_to_of_core = 0
    matched_to_of_noncore = 0
    unmatched_nw = 0
    nw_match_rows = []
    for og_id, (best_of_og, overlap, size) in nw_to_of_matches.items():
        ratio = overlap / size if size else 0
        if best_of_og and ratio >= MATCH_THRESHOLD:
            if best_of_og in of_core_ids:
                status = "matched_core"
                matched_to_of_core += 1
            else:
                status = "matched_noncore"
                matched_to_of_noncore += 1
        else:
            status = "unmatched"
            unmatched_nw += 1
        nw_match_rows.append((og_id, size, best_of_og or "-", overlap, f"{ratio:.2%}", status))

    # 6. 第二步：OrthoFinder 的 Core OG，反向在 NWNet 里找最佳匹配 OG
    of_to_nw_matches: dict[str, tuple[str | None, int, int]] = {}
    for og_id in sorted(of_core_ids):
        genes = of_members.get(og_id, [])
        vote: dict[str, int] = defaultdict(int)
        for g in genes:
            nw_og = nw_gene_to_og_all.get(g)
            if nw_og:
                vote[nw_og] += 1
        if vote:
            best_nw_og, overlap = max(vote.items(), key=lambda kv: kv[1])
        else:
            best_nw_og, overlap = None, 0
        of_to_nw_matches[og_id] = (best_nw_og, overlap, len(genes))

    of_core_matched_to_nw_core = set()
    of_core_only_ogs = []  # OrthoFinder 认为是 Core，但 NWNet 没有对应 Core OG
    for og_id, (best_nw_og, overlap, size) in of_to_nw_matches.items():
        ratio = overlap / size if size else 0
        if best_nw_og and ratio >= MATCH_THRESHOLD and best_nw_og in nw_core_ids:
            of_core_matched_to_nw_core.add(og_id)
        else:
            of_core_only_ogs.append(og_id)

    # 7. 第三步：OrthoFinder 独有 Core OG 涉及的序列，在 NWNet 中的具体归属情况
    status_rows = []
    status_counter: dict[str, int] = defaultdict(int)
    for og_id in sorted(of_core_only_ogs):
        genes = of_members.get(og_id, [])
        for gene in genes:
            nw_og = nw_gene_to_og_all.get(gene)
            if nw_og is None:
                if gene in nw_unassigned:
                    status = "unassigned_in_nwnet"
                else:
                    status = "missing_in_nwnet"  # 既不在任何OG，也不在Unassigned清单（异常情况）
            elif nw_og in nw_core_ids:
                status = "in_nwnet_core_og"
            else:
                per_genome = nw_counts.get(nw_og, {})
                total = len(nw_genomes)
                present = sum(1 for c in per_genome.values() if c > 0)
                ratio = present / total if total else 0
                if ratio >= 0.95:
                    status = "in_nwnet_softcore_og"
                elif ratio >= 0.15:
                    status = "in_nwnet_shell_og"
                else:
                    status = "in_nwnet_cloud_og"
            status_counter[status] += 1
            status_rows.append((og_id, gene, nw_og or "-", status))

    with (OUT_DIR / "unmatched_of_core_gene_status.tsv").open("w") as fh:
        fh.write("OrthoFinder_Core_OG\tGene\tNWNet_OG\tStatus_in_NWNet\n")
        for row in status_rows:
            fh.write("\t".join(row) + "\n")

    with (OUT_DIR / "nwnet_core_vs_orthofinder_match.tsv").open("w") as fh:
        fh.write("NWNet_Core_OG\tGeneCount\tBest_OrthoFinder_OG\tOverlapCount\tOverlapRatio\tStatus\n")
        for row in nw_match_rows:
            fh.write("\t".join(str(x) for x in row) + "\n")

    # 8. 生成 Markdown 报告
    report_lines = []
    report_lines.append("# NWNet vs OrthoFinder Core OG 比较报告\n")
    report_lines.append(f"- Core 判定口径：存在覆盖率 >= {CORE_THRESHOLD:.0%}（与 NWNet Summary.txt 一致）")
    report_lines.append(f"- OG 匹配口径：一方 OG 中 >= {MATCH_THRESHOLD:.0%} 的序列落在对方同一个 OG 中，视为匹配")
    report_lines.append(f"- 基因组数：{len(nw_genomes)}\n")

    report_lines.append("## 总体规模")
    report_lines.append(f"- NWNet Core OG 数量：{len(nw_core_ids)}")
    report_lines.append(f"- OrthoFinder Core OG 数量：{len(of_core_ids)}\n")

    report_lines.append("## 第一步：NWNet 的 Core OG 是否都在 OrthoFinder 的 Core OG 中")
    report_lines.append(f"- 匹配到 OrthoFinder Core OG：{matched_to_of_core} 个")
    report_lines.append(f"- 匹配到 OrthoFinder 非 Core OG（说明 NWNet 认为核心，但 OrthoFinder 判定覆盖率不足或拆分了）：{matched_to_of_noncore} 个")
    report_lines.append(f"- 未在 OrthoFinder 中找到 >= {MATCH_THRESHOLD:.0%} 重叠的对应 OG：{unmatched_nw} 个")
    report_lines.append(f"- 结论：NWNet Core OG 中有 {matched_to_of_core}/{len(nw_core_ids)} "
                         f"（{matched_to_of_core/len(nw_core_ids):.1%}）也被 OrthoFinder 判定为 Core OG。\n")

    report_lines.append("## 第二步：OrthoFinder 找到而 NWNet 未找到的 Core OG")
    report_lines.append(f"- OrthoFinder Core OG 中，能对应到 NWNet Core OG 的：{len(of_core_matched_to_nw_core)} 个")
    report_lines.append(f"- OrthoFinder 独有（NWNet 未能识别为 Core）的 Core OG：{len(of_core_only_ogs)} 个\n")

    report_lines.append("## 第三步：OrthoFinder 独有 Core OG 涉及序列，在 NWNet 中的归属情况")
    report_lines.append("| 归属状态 | 序列条数 | 说明 |")
    report_lines.append("|---|---|---|")
    desc = {
        "in_nwnet_core_og": "该序列实际也在 NWNet 的某个 Core OG 中（说明该 OG 只是部分重叠未达匹配阈值，并非真正遗漏）",
        "in_nwnet_softcore_og": "该序列被 NWNet 归入 SoftCore OG（覆盖率 95%~99%，接近但未达 Core 标准）",
        "in_nwnet_shell_og": "该序列被 NWNet 归入 Shell OG（覆盖率 15%~95%，说明 NWNet 把该基因家族拆分成了多个小 OG）",
        "in_nwnet_cloud_og": "该序列被 NWNet 归入 Cloud OG（覆盖率 <15%，说明该家族在 NWNet 中被严重拆散）",
        "unassigned_in_nwnet": "该序列在 NWNet 中未被聚类，属于 Unassigned",
        "missing_in_nwnet": "该序列在 NWNet 的 OG 和 Unassigned 清单中都找不到（异常，需要人工核查）",
    }
    for status in sorted(status_counter, key=lambda s: -status_counter[s]):
        report_lines.append(f"| {status} | {status_counter[status]} | {desc.get(status, '')} |")

    report_lines.append("\n## 输出文件说明")
    report_lines.append("- `nwnet_core_ogs/<OG_ID>.txt`：NWNet 每个 Core OG 的序列 ID 清单")
    report_lines.append("- `orthofinder_core_ogs/<OG_ID>.txt`：OrthoFinder 每个 Core OG 的序列 ID 清单")
    report_lines.append("- `nwnet_core_og_members.tsv` / `orthofinder_core_og_members.tsv`：Core OG 汇总表")
    report_lines.append("- `nwnet_core_vs_orthofinder_match.tsv`：NWNet 每个 Core OG 在 OrthoFinder 中的最佳匹配及状态明细")
    report_lines.append("- `unmatched_of_core_gene_status.tsv`：OrthoFinder 独有 Core OG 所涉及的每条序列，在 NWNet 中的具体归属明细")

    (OUT_DIR / "comparison_report.md").write_text("\n".join(report_lines) + "\n")

    print("完成。")
    print(f"NWNet Core OG: {len(nw_core_ids)}, OrthoFinder Core OG: {len(of_core_ids)}")
    print(f"NWNet Core -> OrthoFinder Core 匹配: {matched_to_of_core}")
    print(f"OrthoFinder Core 独有（NWNet 未识别）: {len(of_core_only_ogs)}")


if __name__ == "__main__":
    main()
