#!/usr/bin/env bash
# 全矩阵测试: 2 align × 2 mcl × 4 network × 4 weighting = 64 组合
# 支持断点续跑: 已完成的组合(Orthogroups.txt 已存在)会被跳过
set -uo pipefail

export PATH="/Users/zhixy/miniconda3/envs/nwnet/bin:$PATH"
NWNET="/Users/zhixy/PycharmProjects/NWNet/.venv/bin/nwnet"
INPUT="/Users/zhixy/PycharmProjects/NWNet/cmd_test/ecoli5"
OUT_BASE="/Users/zhixy/PycharmProjects/NWNet/cmd_test/out_matrix"
THREADS=4

ALIGN_METHODS=(diamond blastp)
MCL_MODES=(global adaptive)
NETWORK_METHODS=(RBH cutoff GBR GBR_MAD)
WEIGHTINGS=(identity bitscore evalue normbitscore)

mkdir -p "$OUT_BASE"
RESULTS="$OUT_BASE/results.tsv"
# 只在文件不存在时写表头(断点续跑时不覆盖已有结果)
[ -f "$RESULTS" ] || printf "align\tmcl\tnetwork\tweighting\tstatus\torthogroups\n" > "$RESULTS"

TOTAL=0; OK=0; FAIL=0; SKIP=0
for align in "${ALIGN_METHODS[@]}"; do
  for mcl in "${MCL_MODES[@]}"; do
    for net in "${NETWORK_METHODS[@]}"; do
      for w in "${WEIGHTINGS[@]}"; do
        TOTAL=$((TOTAL+1))
        OUT="$OUT_BASE/${align}/${mcl}/${net}/${w}"
        LOG="$OUT_BASE/log_${align}_${mcl}_${net}_${w}.log"
        mkdir -p "$(dirname "$OUT")"

        # 断点续跑: 结果已存在则跳过
        if [ -f "$OUT/Orthogroups/Orthogroups.txt" ]; then
          echo "[$(date '+%H:%M:%S')] ($TOTAL/64) $align / $mcl / $net / $w — 跳过(已完成)"
          SKIP=$((SKIP+1))
          continue
        fi

        echo "[$(date '+%H:%M:%S')] ($TOTAL/64) $align / $mcl / $net / $w"
        if "$NWNET" run --input-dir "$INPUT" --output-dir "$OUT" --threads "$THREADS" \
             --align-method "$align" --mcl-mode "$mcl" --network-method "$net" \
             --weighting "$w" --clean-intermediates --force > "$LOG" 2>&1; then
          OG="$OUT/Orthogroups/Orthogroups.txt"
          if [ -f "$OG" ]; then
            NOG=$(awk 'NR>1{c++} END{print c+0}' "$OG")
            printf "%s\t%s\t%s\t%s\tOK\t%d\n" "$align" "$mcl" "$net" "$w" "$NOG" >> "$RESULTS"
            echo "    ✓ OK ($NOG orthogroups)"
            OK=$((OK+1))
          else
            printf "%s\t%s\t%s\t%s\tNO_OUTPUT\t0\n" "$align" "$mcl" "$net" "$w" >> "$RESULTS"
            echo "    ✗ 无产物"
            FAIL=$((FAIL+1))
          fi
        else
          printf "%s\t%s\t%s\t%s\tFAIL\t0\n" "$align" "$mcl" "$net" "$w" >> "$RESULTS"
          echo "    ✗ 失败(看 $LOG)"
          FAIL=$((FAIL+1))
        fi
      done
    done
  done
done

echo ""
echo "======== 本次: 新完成 $OK, 跳过 $SKIP, 失败 $FAIL ========"
echo "结果: $RESULTS"
echo "--- 汇总(去重) ---"
cat "$RESULTS"
