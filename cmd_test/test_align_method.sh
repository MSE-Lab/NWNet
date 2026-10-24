#!/usr/bin/env bash
# 测试三种 --align-method 后端(diamond / blastp / mmseqs2)在 ecoli5 上能否完整跑通
set -uo pipefail

export PATH="/Users/zhixy/miniconda3/envs/nwnet/bin:$PATH"
NWNET="/Users/zhixy/PycharmProjects/NWNet/.venv/bin/nwnet"
INPUT="/Users/zhixy/PycharmProjects/NWNet/cmd_test/ecoli5"
OUT_BASE="/Users/zhixy/PycharmProjects/NWNet/cmd_test/out_align"
THREADS=4

mkdir -p "$OUT_BASE"

for method in diamond blastp mmseqs2; do
    OUT="$OUT_BASE/$method"
    LOG="$OUT_BASE/${method}.log"
    echo "=================================================="
    echo "测试 --align-method $method  ($(date '+%H:%M:%S'))"
    echo "=================================================="
    if "$NWNET" run --input-dir "$INPUT" --output-dir "$OUT" --threads "$THREADS" --align-method "$method" --force > "$LOG" 2>&1; then
        OG="$OUT/Orthogroups/Orthogroups.txt"
        if [ -f "$OG" ]; then
            NOG=$(awk 'NR>1{c++} END{print c+0}' "$OG")
            echo ">>> ✓ $method 成功: $NOG 个 orthogroup"
        else
            echo ">>> ✗ $method: 运行结束但无 Orthogroups.txt"
            tail -20 "$LOG"
        fi
    else
        echo ">>> ✗ $method: 运行失败, 日志末尾:"
        tail -25 "$LOG"
    fi
    echo ""
done
