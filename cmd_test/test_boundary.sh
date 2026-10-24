#!/usr/bin/env bash
# run 子命令参数边界测试: 每个参数单独变到边界值, 其余保持默认
# 支持断点续跑(Orthogroups.txt 已存在则跳过)
set -uo pipefail

export PATH="/Users/zhixy/miniconda3/envs/nwnet/bin:$PATH"
NWNET="/Users/zhixy/PycharmProjects/NWNet/.venv/bin/nwnet"
INPUT="/Users/zhixy/PycharmProjects/NWNet/cmd_test/ecoli5"
OUT_BASE="/Users/zhixy/PycharmProjects/NWNet/cmd_test/out_boundary"
THREADS=4

# 用例: "label|额外参数"(label 用于输出目录名)
CASES=(
  "k_2|--k 2"
  "k_4|--k 4"
  "p_0|--p 0.0"
  "p_1|--p 1.0"
  "min_identity_80|--min-identity 80"
  "min_coverage_0.9|--min-coverage 0.9"
  "max_evalue_1e-10|--max-evalue 1e-10"
  "diamond_fast|--diamond-mode fast"
  "diamond_sensitive|--diamond-mode sensitive"
  "no_makeup|--no-unassigned-makeup"
  "cutoff_minweight_0.8|--network-method cutoff --min-weight 0.8"
  "max_rep_1|--max-representatives 1"
  "max_rep_10|--max-representatives 10"
  "cc_discount_0|--cross-cc-weight-discount 0.0"
  "cc_discount_1|--cross-cc-weight-discount 1.0"
  "global_inflation_2|--mcl-mode global --inflation 2.0"
  "global_inflation_5|--mcl-mode global --inflation 5.0"
  "modularity_0.8|--modularity-threshold 0.8"
  "inflation_range|--inflation-min 1.5 --inflation-max 2.5"
  "copy_num_5|--copy-number-threshold 5.0"
  "no_softcore|--no-softcore-rescue"
  "benchmark_pairwise|--benchmark-export pairwise"
  "softcore_cov_0.5|--softcore-coverage-threshold 0.5"
)

mkdir -p "$OUT_BASE"
RESULTS="$OUT_BASE/results.tsv"
[ -f "$RESULTS" ] || printf "case\tstatus\torthogroups\n" > "$RESULTS"

TOTAL=${#CASES[@]}; OK=0; FAIL=0; SKIP=0
for entry in "${CASES[@]}"; do
    label="${entry%%|*}"
    extra="${entry#*|}"
    OUT="$OUT_BASE/$label"
    LOG="$OUT_BASE/log_$label.log"
    idx=$((OK+FAIL+SKIP+1))
    echo "[$(date '+%H:%M:%S')] ($idx/$TOTAL) $label  [$extra]"

    # 断点续跑
    if [ -f "$OUT/Orthogroups/Orthogroups.txt" ]; then
        echo "    ↷ 跳过(已完成)"
        SKIP=$((SKIP+1)); continue
    fi

    if "$NWNET" run --input-dir "$INPUT" --output-dir "$OUT" --threads "$THREADS" \
         $extra --clean-intermediates --force > "$LOG" 2>&1; then
        if [ -f "$OUT/Orthogroups/Orthogroups.txt" ]; then
            NOG=$(awk 'NR>1{c++} END{print c+0}' "$OUT/Orthogroups/Orthogroups.txt")
            printf "%s\tOK\t%d\n" "$label" "$NOG" >> "$RESULTS"
            echo "    ✓ OK ($NOG orthogroups)"
            OK=$((OK+1))
        else
            printf "%s\tNO_OUTPUT\t0\n" "$label" >> "$RESULTS"
            echo "    ✗ 无产物"
            FAIL=$((FAIL+1))
        fi
    else
        printf "%s\tFAIL\t0\n" "$label" >> "$RESULTS"
        echo "    ✗ 失败(看 $LOG):"
        tail -8 "$LOG"
        FAIL=$((FAIL+1))
    fi
done

echo ""
echo "======== 完成: 新完成 $OK, 跳过 $SKIP, 失败 $FAIL ========"
echo "结果: $RESULTS"
cat "$RESULTS"
