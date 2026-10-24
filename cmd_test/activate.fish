# =============================================================================
# cmd_test/activate.fish — NWNet 测试环境激活脚本(fish 版)
#
#   用法:  source cmd_test/activate.fish
#
# 作用:
#   1. 把第三方工具(diamond/mcl/mafft/trimal/FastTree/blast/mmseqs)的 bin 加到 PATH
#   2. 定义 nwnet 命令, 指向项目 .venv 里的 nwnet
# =============================================================================

set -gx PATH /Users/zhixy/miniconda3/envs/nwnet/bin $PATH

function nwnet
    /Users/zhixy/PycharmProjects/NWNet/.venv/bin/nwnet $argv
end

echo "=== NWNet 测试环境已激活 ==="
echo "nwnet 版本: "(/Users/zhixy/PycharmProjects/NWNet/.venv/bin/nwnet --version)
echo "第三方工具:"
for t in diamond mcl mafft trimal FastTree blastp mmseqs
    if command -q $t
        echo "  ✓ $t "(command -v $t)
    else
        echo "  ✗ $t 未找到"
    end
end
