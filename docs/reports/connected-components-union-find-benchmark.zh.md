# Connected Components Union-Find 候选实现测试报告

## 目的

测试第二部分 connected components 划分是否可以从 BFS 邻接表实现替换为 Union-Find 实现。

默认实现：

```text
connected_components
```

候选实现：

```text
connected_components_union_find
```

## 方法差异

当前 BFS 实现会构造完整邻接表：

```text
dict[int, set[int]]
```

每条无向边会被保存两次：

```text
u -> v
v -> u
```

Union-Find 实现不构造完整邻接表，只维护：

```text
parent: node -> root
size: root -> component_size
```

遍历边时执行 union，最后按 root 收集 component。

## 结果一致性

新增单元测试要求 Union-Find 与 BFS 输出完全一致，包括组件排序：

```text
先按 component size 从大到小
size 相同时按最小 protein_index 从小到大
```

因此如果切换默认实现，后续代表序列选择依赖的 `cc_id` 顺序也应保持一致。

## 本地 benchmark 结果

```text
case              method         seconds   peak_mb
1000:5000         bfs_adjacency  0.005     0.799
1000:5000         union_find     0.003     0.110
3000:20000        bfs_adjacency  0.022     2.865
3000:20000        union_find     0.011     0.438
8000:60000        bfs_adjacency  0.079     8.817
8000:60000        union_find     0.035     1.188
12000:120000      bfs_adjacency  0.181     20.936
12000:120000      union_find     0.080     1.751
```

注意：`peak_mb` 来自 Python `tracemalloc`，只代表 Python 层分配峰值，不等同于系统整体 RSS。

## 初步结论

在本地合成图上，Union-Find 同时更快、内存更低。

与 Jaccard 排序邻接表候选实现相比，Union-Find 更适合优先考虑切换默认，因为：

- CC 划分只需要连通关系，不需要邻居集合。
- Union-Find 避免完整 `dict[int, set[int]]` 邻接表。
- 本地测试没有出现速度下降。

当前版本暂不替换默认流程，建议先在真实网络上验证。

## 远程真实数据测试命令

完整真实网络：

```bash
python benchmarks/benchmark_connected_components.py \
  --network output/network_optimization/optimized_network.tsv
```

先抽样 100 万条边：

```bash
python benchmarks/benchmark_connected_components.py \
  --network output/network_optimization/optimized_network.tsv \
  --max-edges 1000000
```

合成网络测试：

```bash
python benchmarks/benchmark_connected_components.py \
  --cases 1000:5000 3000:20000 8000:60000 12000:120000
```

## 后续建议

如果真实数据上 Union-Find 仍然同时更快且内存更低，可以考虑直接将第二部分默认 CC 划分从：

```text
connected_components
```

替换为：

```text
connected_components_union_find
```

这个切换不应改变输出结果，只改变 CC 划分的内部计算方式。
