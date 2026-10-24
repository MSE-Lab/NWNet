#!/usr/bin/env bash
# pan 子命令参数边界测试: 每个参数单独变到边界/开关值, 其余保持默认
# 支持断点续跑(summary.json 已存在则跳过)
set -uo pipefail

export PATH="/Users/zhixy/miniconda3/envs/nwnet/bin:$PATH"
NWNET="/Users/zhixy/PycharmProjects/NWNet/.venv/bin/nwnet"
INPUT="cmd_test/out_matrix/diamond/adaptive/RBH/normalized_bitscore/Orthogroups/Orthogroups.txt"
OUT_BASE="/Users/zhixy/PycharmProjects/NWNet/cmd_test/out_pan_boundary"
mkdir -p "$OUT_BASE"

CASES=(
  "format_nwnet_txt|--format nwnet_txt"
  "core_1.0|--core-threshold 1.0"
  "softcore_0.99|--softcore-threshold 0.99"
  "shell_0.5|--shell-threshold 0.5"
  "curve_perm_10|--curve-permutations 10"
  "seed_1|--seed 1"
  "no_fit_heaps|--no-fit-heaps"
  "no_fit_core_decay|--no-fit-core-decay"
  "no_bootstrap|--no-bootstrap-saturation"
  "bootstrap_n_50|--bootstrap-n 50"
  "extrapolation_1.5|--extrapolation-factor 1.5"
  "no_pca|--no-pca"
  "no_mds|--no-mds"
  "ordination_3|--ordination-components 3"
  "mds_hamming|--mds-metric hamming"
  "heatmap_frac_0.5|--heatmap-sample-frac 0.5"
  "heatmap_cap_100|--heatmap-core-cap 100"
  "plots_subset|--plots curve,pie"
)

RESULTS="$OUT_BASE/results.tsv"
[ -f "$RESULTS" ] || printf "case\tstatus\tsummary_json\n" > "$RESULTS"

TOTAL=${#CASES[@]}; OK=0; FAIL=0; SKIP=0
for entry in "${CASES[@]}"; do
    label="${entry%%|*}"
    extra="${entry#*|}"
    OUT="$OUT_BASE/$label"
    LOG="$OUT_BASE/log_$label.log"
    idx=$((OK+FAIL+SKIP+1))
    echo "[$(date '+%H:%M:%S')] ($idx/$TOTAL) $label  [$extra]"

    if [ -f "$OUT/summary.json" ]; then
        echo "    ↷ 跳过(已完成)"; SKIP=$((SKIP+1)); continue
    fi

    if "$NWNET" pan -i "$INPUT" -o "$OUT" --force $extra > "$LOG" 2>&1; then
        if [ -f "$OUT/summary.json" ]; then
            printf "%s\tOK\tyes\n" "$label" >> "$RESULTS"
            echo "    ✓ OK"
            OK=$((OK+1))
        else
            printf "%s\tNO_OUTPUT\tno\n" "$label" >> "$RESULTS"
            echo "    ✗ 无 summary.json"
            FAIL=$((FAIL+1))
        fi
    else
        printf "%s\tFAIL\tno\n" "$label" >> "$RESULTS"
        echo "    ✗ 失败:"
        tail -10 "$LOG"
        FAIL=$((FAIL+1))
    fi
done

echo ""
echo "======== 完成: 新完成 $OK, 跳过 $SKIP, 失败 $FAIL ========"
echo "结果: $RESULTS"
cat "$RESULTS"
