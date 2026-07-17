# Jaccard 候选实现测试报告

## 目的

本次只测试 Jaccard 权重优化阶段的替代实现，不改变 NWNet 默认流程。

默认实现：

```text
jaccard_update
```

候选实现：

```text
jaccard_update_sorted_adjacency
```

候选实现使用排序邻接表和双指针交集计算，目标是减少 Jaccard 阶段 `dict[int, set[int]]` 带来的内存压力。

## 当前结论

候选实现已经通过单元测试，输出权重与默认实现一致。

本地合成网络 benchmark 显示：

- 排序邻接表实现峰值内存明显更低。
- 在较小图上，排序邻接表可能更快。
- 在较大稀疏随机图上，排序邻接表可能比当前 `set` 实现慢。

因此，当前不建议直接替换默认实现。下一步应在真实 `optimized_network.tsv` 上测试，再决定是否引入参数或切换默认。

## 本地测试结果

```text
case              method            seconds   peak_mb
1000:5000         set_adjacency     0.036     1.113
1000:5000         sorted_adjacency  0.030     0.574
3000:20000        set_adjacency     0.163     4.112
3000:20000        sorted_adjacency  0.125     2.213
8000:60000        set_adjacency     0.488     12.506
8000:60000        sorted_adjacency  0.512     6.414
12000:120000      set_adjacency     1.025     28.909
12000:120000      sorted_adjacency  1.213     12.513
```

注意：`peak_mb` 来自 Python `tracemalloc`，只代表 Python 层分配峰值，不等同于系统 `free -h` 中看到的整体 RSS。

## 远程真实数据测试命令

完整真实网络：

```bash
python benchmarks/benchmark_jaccard.py \
  --network output/intermediates/network_optimization/optimized_network.tsv
```

如果完整网络太大，可以先抽样：

```bash
python benchmarks/benchmark_jaccard.py \
  --network output/intermediates/network_optimization/optimized_network.tsv \
  --max-edges 1000000
```

合成网络测试：

```bash
python benchmarks/benchmark_jaccard.py \
  --cases 1000:5000 3000:20000 8000:60000 12000:120000
```

## 判断标准

如果真实数据上：

```text
sorted_adjacency 速度不慢于 set_adjacency，且内存明显降低
```

则可以考虑后续将其作为默认实现。

如果真实数据上：

```text
sorted_adjacency 明显更慢，但内存降低明显
```

则更适合做成可选参数，例如后续讨论是否加入：

```text
--jaccard-method set
--jaccard-method sorted
```

当前版本暂不新增流程参数，只提供候选函数和 benchmark 脚本。
