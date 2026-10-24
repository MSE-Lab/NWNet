#!/usr/bin/env bash
# compare 子命令参数边界测试: 补测 --name-a/b, --format-a/b, --min-split-genes/ratio
set -uo pipefail

export PATH="/Users/zhixy/miniconda3/envs/nwnet/bin:$PATH"
NWNET="/Users/zhixy/PycharmProjects/NWNet/.venv/bin/nwnet"
A="cmd_test/out_matrix/diamond/adaptive/RBH/normalized_bitscore/Orthogroups/Orthogroups.txt"
B="cmd_test/out_matrix/blastp/adaptive/RBH/normalized_bitscore/Orthogroups/Orthogroups.txt"
OUT_BASE="/Users/zhixy/PycharmProjects/NWNet/cmd_test/out_compare_boundary"
mkdir -p "$OUT_BASE"

CASES=(
  "name|--name-a NWNet --name-b OrthoFinder"
  "format|--format-a nwnet_txt --format-b nwnet_txt"
  "min_split_genes_5|--min-split-genes 5"
  "min_split_ratio_0.5|--min-split-ratio 0.5"
  "min_split_combo|--min-split-genes 1 --min-split-ratio 0.9"
  "all_params|--name-a A --name-b B --format-a nwnet_txt --format-b nwnet_txt --min-split-genes 5 --min-split-ratio 0.5"
)

RESULTS="$OUT_BASE/results.tsv"
printf "case\tstatus\n" > "$RESULTS"

TOTAL=${#CASES[@]}; OK=0; FAIL=0
for entry in "${CASES[@]}"; do
    label="${entry%%|*}"
    extra="${entry#*|}"
    LOG="$OUT_BASE/log_$label.txt"
    echo "[$(date '+%H:%M:%S')] ($((OK+FAIL+1))/$TOTAL) $label  [$extra]"
    if "$NWNET" compare -a "$A" -b "$B" $extra > "$LOG" 2>&1; then
        printf "%s\tOK\n" "$label" >> "$RESULTS"
        echo "    ✓ OK"
        OK=$((OK+1))
    else
        printf "%s\tFAIL\n" "$label" >> "$RESULTS"
        echo "    ✗ 失败:"; tail -10 "$LOG"
        FAIL=$((FAIL+1))
    fi
done

echo ""
echo "======== 完成: $OK 成功, $FAIL 失败 ========"
cat "$RESULTS"
