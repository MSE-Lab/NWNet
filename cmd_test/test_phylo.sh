#!/usr/bin/env bash
# phylo 子命令测试: 建 supermatrix 物种树(MAFFT + trimAl + FastTree)
set -uo pipefail

export PATH="/Users/zhixy/miniconda3/envs/nwnet/bin:$PATH"
NWNET="/Users/zhixy/PycharmProjects/NWNet/.venv/bin/nwnet"
INPUT="cmd_test/out_matrix/diamond/adaptive/RBH/normalized_bitscore/Orthogroups/Orthogroups.txt"
FASTA_DIR="cmd_test/ecoli5"
OUT_BASE="/Users/zhixy/PycharmProjects/NWNet/cmd_test/out_phylo"
mkdir -p "$OUT_BASE"

CASES=(
  "phylo_basic|"
  "phylo_max_genes_50|--max-genes 50"
  "phylo_trimal_gappyout|--trimal-mode gappyout"
  "phylo_parallel|--threads 2 --jobs 2"
  "phylo_no_keep|--no-keep-intermediates"
  "phylo_core_0.95|--core-threshold 0.95"
)

RESULTS="$OUT_BASE/results.tsv"
[ -f "$RESULTS" ] || printf "case\tstatus\ttree_nwk\tsupermatrix\n" > "$RESULTS"

TOTAL=${#CASES[@]}; OK=0; FAIL=0; SKIP=0
for entry in "${CASES[@]}"; do
    label="${entry%%|*}"
    extra="${entry#*|}"
    OUT="$OUT_BASE/$label"
    LOG="$OUT_BASE/log_$label.txt"
    idx=$((OK+FAIL+SKIP+1))
    echo "[$(date '+%H:%M:%S')] ($idx/$TOTAL) $label  [$extra]"

    if [ -f "$OUT/tree.nwk" ]; then
        echo "    ↷ 跳过(已完成)"; SKIP=$((SKIP+1)); continue
    fi

    if "$NWNET" phylo -i "$INPUT" --fasta-dir "$FASTA_DIR" -o "$OUT" --force $extra > "$LOG" 2>&1; then
        T=$( [ -f "$OUT/tree.nwk" ] && echo yes || echo no )
        S=$( [ -f "$OUT/supermatrix.fasta" ] && echo yes || echo no )
        printf "%s\tOK\t%s\t%s\n" "$label" "$T" "$S" >> "$RESULTS"
        echo "    ✓ OK (tree.nwk=$T, supermatrix=$S)"
        OK=$((OK+1))
    else
        printf "%s\tFAIL\tno\tno\n" "$label" >> "$RESULTS"
        echo "    ✗ 失败:"; tail -15 "$LOG"
        FAIL=$((FAIL+1))
    fi
done

echo ""
echo "======== 完成: 新完成 $OK, 跳过 $SKIP, 失败 $FAIL ========"
cat "$RESULTS"
