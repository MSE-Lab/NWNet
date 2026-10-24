#!/usr/bin/env bash
# 异常输入处理 + 断点续跑测试
set -uo pipefail

export PATH="/Users/zhixy/miniconda3/envs/nwnet/bin:$PATH"
NWNET="/Users/zhixy/PycharmProjects/NWNet/.venv/bin/nwnet"
INPUT="cmd_test/ecoli5"
OG="cmd_test/out_matrix/diamond/adaptive/RBH/normalized_bitscore/Orthogroups/Orthogroups.txt"
OUT_BASE="/Users/zhixy/PycharmProjects/NWNet/cmd_test/out_errors"
mkdir -p "$OUT_BASE"
EMPTY_DIR="$OUT_BASE/empty_input"
mkdir -p "$EMPTY_DIR"

# 判断错误是否"优雅"(非零退出 + 无 segfault/无未捕获 traceback)
test_error() {
    local label="$1"; shift
    local log="$OUT_BASE/err_$label.txt"
    "$@" > "$log" 2>&1
    local code=$?
    if [ $code -eq 0 ]; then
        echo "✗ $label: 意外成功(exit 0), 应该报错"
    elif grep -qE "Segmentation fault|Traceback \(most recent call last\)" "$log"; then
        echo "⚠ $label: 崩溃/未捕获异常(exit $code):"; sed -n '1,3p' "$log"
    else
        echo "✓ $label: 优雅拒绝(exit $code): $(head -1 "$log")"
    fi
}

echo "========== 1. 非法参数值 =========="
test_error net_method_invalid  "$NWNET" run --input-dir "$INPUT" --output-dir "$OUT_BASE/e1" --network-method foo
test_error weighting_invalid   "$NWNET" run --input-dir "$INPUT" --output-dir "$OUT_BASE/e2" --weighting xxx
test_error align_invalid       "$NWNET" run --input-dir "$INPUT" --output-dir "$OUT_BASE/e3" --align-method xxx
test_error mcl_mode_invalid    "$NWNET" run --input-dir "$INPUT" --output-dir "$OUT_BASE/e4" --mcl-mode xxx

echo ""
echo "========== 2. 数值越界 =========="
test_error k_too_large         "$NWNET" run --input-dir "$INPUT" --output-dir "$OUT_BASE/e5" --k 100
test_error inflation_below_1   "$NWNET" run --input-dir "$INPUT" --output-dir "$OUT_BASE/e6" --mcl-mode global --inflation 0.5
test_error min_identity_200    "$NWNET" run --input-dir "$INPUT" --output-dir "$OUT_BASE/e7" --min-identity 200
test_error min_coverage_2      "$NWNET" run --input-dir "$INPUT" --output-dir "$OUT_BASE/e8" --min-coverage 2.0

echo ""
echo "========== 3. 空输入目录 =========="
test_error empty_input         "$NWNET" run --input-dir "$EMPTY_DIR" --output-dir "$OUT_BASE/e9"

echo ""
echo "========== 4. 缺失外部工具(受限 PATH) =========="
test_error missing_diamond     env PATH="/usr/bin:/bin:/usr/sbin:/sbin" "$NWNET" run --input-dir "$INPUT" --output-dir "$OUT_BASE/e10" --threads 4

echo ""
echo "========== 5. compare/pan 输入不存在 =========="
test_error compare_missing     "$NWNET" compare -a "$OUT_BASE/nonexistent.txt" -b "$OUT_BASE/nonexistent2.txt"
test_error pan_missing         "$NWNET" pan -i "$OUT_BASE/nonexistent.txt" -o "$OUT_BASE/e11"

echo ""
echo "========== 6. 断点续跑/force 行为 =========="
RESUME_DIR="$OUT_BASE/resume_demo"
echo "--- 首次完整运行(保留中间产物) ---"
"$NWNET" run --input-dir "$INPUT" --output-dir "$RESUME_DIR" --threads 4 --force > "$OUT_BASE/resume_first.log" 2>&1 && echo "  首次运行 ✓" || echo "  首次运行 ✗"
echo "--- 再次运行(不带 --force) ---"
"$NWNET" run --input-dir "$INPUT" --output-dir "$RESUME_DIR" --threads 4 > "$OUT_BASE/resume_noforce.log" 2>&1
echo "  exit=$? (日志首行: $(head -1 "$OUT_BASE/resume_noforce.log"))"
echo "--- 再次运行(带 --force) ---"
"$NWNET" run --input-dir "$INPUT" --output-dir "$RESUME_DIR" --threads 4 --force > "$OUT_BASE/resume_force.log" 2>&1 && echo "  带 --force 重跑 ✓" || echo "  带 --force 重跑 ✗"

echo ""
echo "========== 完成 =========="
