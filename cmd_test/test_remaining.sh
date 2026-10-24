#!/usr/bin/env bash
# 补测剩余参数: run(~15) + pan(2) + phylo(~7)
set -uo pipefail

export PATH="/Users/zhixy/miniconda3/envs/nwnet/bin:$PATH"
NWNET="/Users/zhixy/PycharmProjects/NWNet/.venv/bin/nwnet"
FASTA_DIR="cmd_test/ecoli5"
OG="cmd_test/out_matrix/diamond/adaptive/RBH/normalized_bitscore/Orthogroups/Orthogroups.txt"
OUT_BASE="/Users/zhixy/PycharmProjects/NWNet/cmd_test/out_remaining"
mkdir -p "$OUT_BASE"

# 外部工具路径
MCL_BIN="/Users/zhixy/miniconda3/envs/nwnet/bin/mcl"
MAFFT_BIN="/Users/zhixy/miniconda3/envs/nwnet/bin/mafft"
TRIMAL_BIN="/Users/zhixy/miniconda3/envs/nwnet/bin/trimal"
FASTTREE_BIN="/Users/zhixy/miniconda3/envs/nwnet/bin/FastTree"

# 生成 genome-map 文件(gene_id<TAB>genome)
GENOME_MAP="$OUT_BASE/genome_map.tsv"
awk '{for(i=2;i<=NF;i++){split($i,a,"|"); if(a[1]!="") print $i"\t"a[1]}}' "$OG" | sort -u > "$GENOME_MAP"
echo "已生成 genome_map.tsv: $(wc -l < "$GENOME_MAP") 行"

RESULTS="$OUT_BASE/results.tsv"
[ -f "$RESULTS" ] || printf "case\tsubcmd\tstatus\n" > "$RESULTS"

run_case() {
    local subcmd="$1"; local label="$2"; shift 2
    local LOG="$OUT_BASE/log_${label}.txt"
    local idx=$(awk 'END{print NR}' "$RESULTS")
    echo "[$(date '+%H:%M:%S')] ($((idx))/24) [$subcmd] $label  [$*]"
    if "$@" > "$LOG" 2>&1; then
        printf "%s\t%s\tOK\n" "$label" "$subcmd" >> "$RESULTS"
        echo "    ✓ OK"
    else
        printf "%s\t%s\tFAIL\n" "$label" "$subcmd" >> "$RESULTS"
        echo "    ✗ 失败:"; tail -8 "$LOG"
    fi
}

# ===================== run 剩余参数(15) =====================
R() { run_case run "$1" "$NWNET" run --input-dir "$FASTA_DIR" --output-dir "$OUT_BASE/run_$1" --threads 4 --clean-intermediates --force ${2:-}; }
R threads_1          "--threads 1"
R rbh_parallel_2     "--rbh-parallel-jobs 2"
R min_cc_rep_1       "--min-cc-size-for-representatives 1"
R skip_meta_1        "--skip-largest-meta-components 1"
R max_meta_100       "--max-meta-component-protein-count 100"
R mcl_exec           "--mcl-executable $MCL_BIN"
R min_cc_adaptive_2  "--min-cc-size-for-adaptive-mcl 2"
R genome_cov_0.5     "--genome-coverage-threshold 0.5"
R single_copy_0.5    "--single-copy-threshold 0.5"
R no_post_mcl        "--no-post-mcl-refinement"
R post_conn_0        "--post-mcl-min-connectivity 0.0"
R post_jaccard_0     "--post-mcl-min-genome-jaccard 0.0"
R softcore_sc_0.99   "--softcore-single-copy-threshold 0.99"
R softcore_filters   "--softcore-min-identity 50 --softcore-min-coverage 0.9 --softcore-max-evalue 1e-10"

# ===================== pan 剩余参数(2) =====================
run_case pan pan_genome_map "$NWNET" pan -i "$OG" -o "$OUT_BASE/pan_genome_map" --genome-map "$GENOME_MAP" --force
run_case pan pan_delimiter "$NWNET" pan -i "$OG" -o "$OUT_BASE/pan_delimiter" --genome-delimiter "|" --force

# ===================== phylo 剩余参数(7) =====================
P() { run_case phylo "$1" "$NWNET" phylo -i "$OG" --fasta-dir "$FASTA_DIR" -o "$OUT_BASE/phylo_$1" --max-genes 50 --force ${2:-}; }
P format_nwnet_txt    "--format nwnet_txt"
P genome_map          "--genome-map $GENOME_MAP"
P delimiter_pipe      "--genome-delimiter |"
P min_genes_2         "--min-genes 2"
P mafft_bin           "--mafft-bin $MAFFT_BIN"
P trimal_bin          "--trimal-bin $TRIMAL_BIN"
P fasttree_bin        "--fasttree-bin $FASTTREE_BIN"

echo ""
echo "======== 完成 ========"
cat "$RESULTS"
