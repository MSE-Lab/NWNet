#!/usr/bin/env bash
# =============================================================================
# cmd_test/activate.sh — NWNet 测试环境激活脚本(bash 版, 供后台任务/自动化脚本)
#
#   用法:  source cmd_test/activate.sh
#
# 作用: 同 activate.fish, 但用 bash 语法; 给后台批量测试脚本用。
# =============================================================================

export PATH="/Users/zhixy/miniconda3/envs/nwnet/bin:$PATH"

nwnet() {
    /Users/zhixy/PycharmProjects/NWNet/.venv/bin/nwnet "$@"
}

echo "[activate.sh] PATH 已加入第三方工具; nwnet 命令已就绪"
