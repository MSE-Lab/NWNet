#!/usr/bin/env bash
# compare 和 pan 子命令测试
set -uo pipefail

export PATH="/Users/zhixy/miniconda3/envs/nwnet/bin:$PATH"
NWNET="/Users/zhixy/PycharmProjects/NWNet/.venv/bin/nwnet"
OUT="/Users/zhixy/PycharmProjects/NWNet/cmd_test/out_compare_pan"
mkdir -p "$OUT"

# 输入: 之前矩阵测试跑出的 orthogroup 文件(目录名用旧值 normalized_bitscore)
A="cmd_test/out_matrix/diamond/adaptive/RBH/normalized_bitscore/Orthogroups/Orthogroups.txt"
B="cmd_test/out_matrix/blastp/adaptive/RBH/normalized_bitscore/Orthogroups/Orthogroups.txt"
C="cmd_test/out_matrix/diamond/adaptive/cutoff/normalized_bitscore/Orthogroups/Orthogroups.txt"

run_case() {
    local label="$1"; shift
    echo "=================================================="
    echo "测试 $label"
    if "$@" > "$OUT/log_$label.txt" 2>&1; then
        echo ">>> ✓ $label 成功"
        return 0
    else
        echo ">>> ✗ $label 失败, 日志末尾:"
        tail -15 "$OUT/log_$label.txt"
        return 1
    fi
}

echo "### 输入文件检查 ###"
for f in "$A" "$B" "$C"; do [ -f "$f" ] && echo "  存在: $f" || echo "  ✗ 缺失: $f"; done
echo ""

echo "========== compare 测试 =========="
run_case compare_basic     "$NWNET" compare -a "$A" -b "$B"
run_case compare_cutoff    "$NWNET" compare -a "$A" -b "$C"
run_case compare_report    "$NWNET" compare -a "$A" -b "$B" -o "$OUT/compare_report" --force
run_case compare_singleton "$NWNET" compare -a "$A" -b "$B" --unassigned-mode singleton
echo ""

echo "========== pan 测试 =========="
run_case pan_basic         "$NWNET" pan -i "$A" -o "$OUT/pan_basic" --force
run_case pan_thresholds    "$NWNET" pan -i "$A" -o "$OUT/pan_thresholds" --core-threshold 0.95 --softcore-threshold 0.9 --shell-threshold 0.1 --force
run_case pan_plots_none    "$NWNET" pan -i "$A" -o "$OUT/pan_plots_none" --plots none --force
run_case pan_svg           "$NWNET" pan -i "$A" -o "$OUT/pan_svg" --plot-format svg --force
echo ""

echo "========== 结果检查 =========="
echo "compare 报告 report.md: $([ -f "$OUT/compare_report/report.md" ] && echo 有 || echo 无)"
for d in pan_basic pan_thresholds pan_plots_none pan_svg; do
    echo "$d: report.md=$([ -f "$OUT/$d/report.md" ] && echo 有 || echo 无), summary.json=$([ -f "$OUT/$d/summary.json" ] && echo 有 || echo 无)"
done
