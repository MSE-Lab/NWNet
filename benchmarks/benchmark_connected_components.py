from __future__ import annotations

import argparse
import gc
import random
import sys
import time
import tracemalloc
from collections.abc import Callable
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from nwnet.network_optimization.graph_io import WeightedEdge
from nwnet.network_optimization.graph_utils import connected_components, connected_components_union_find


ComponentFunction = Callable[[list[WeightedEdge]], list[set[int]]]


class BenchmarkResult:
    def __init__(self, seconds: float, peak_mb: float, component_count: int, result_hash: int) -> None:
        self.seconds = seconds
        self.peak_mb = peak_mb
        self.component_count = component_count
        self.result_hash = result_hash


def main() -> int:
    args = parse_args()
    cases = load_cases(args)
    print("case\tmethod\tnodes\tedges\tcomponents\tseconds\tpeak_mb\tresult_hash")
    for case_name, node_count, edges in cases:
        for method_name, function in [
            ("bfs_adjacency", connected_components),
            ("union_find", connected_components_union_find),
        ]:
            result = benchmark_one(function, edges)
            print(
                "\t".join(
                    [
                        case_name,
                        method_name,
                        str(node_count),
                        str(len(edges)),
                        str(result.component_count),
                        f"{result.seconds:.6f}",
                        f"{result.peak_mb:.3f}",
                        str(result.result_hash),
                    ]
                )
            )
    return 0


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Benchmark NWNet connected component implementations.")
    parser.add_argument(
        "--cases",
        nargs="*",
        default=["1000:5000", "3000:20000", "8000:60000"],
        help="Synthetic cases as node_count:edge_count. Ignored when --network is set.",
    )
    parser.add_argument(
        "--network",
        type=Path,
        default=None,
        help="Optional real TSV network with source_protein_index and target_protein_index.",
    )
    parser.add_argument("--max-edges", type=int, default=None, help="Read at most this many edges from --network.")
    parser.add_argument("--seed", type=int, default=42)
    return parser.parse_args()


def load_cases(args: argparse.Namespace) -> list[tuple[str, int, list[WeightedEdge]]]:
    if args.network is not None:
        edges, node_count = read_network(args.network, args.max_edges)
        return [(args.network.name, node_count, edges)]
    cases = []
    for index, case in enumerate(args.cases):
        node_count_text, edge_count_text = case.split(":", 1)
        node_count = int(node_count_text)
        edge_count = int(edge_count_text)
        edges = generate_edges(node_count, edge_count, args.seed + index)
        cases.append((case, node_count, edges))
    return cases


def generate_edges(node_count: int, edge_count: int, seed: int) -> list[WeightedEdge]:
    if node_count < 2:
        raise ValueError("node_count must be at least 2")
    max_edges = node_count * (node_count - 1) // 2
    if edge_count > max_edges:
        raise ValueError(f"edge_count {edge_count} exceeds complete graph edge count {max_edges}")
    rng = random.Random(seed)
    seen: set[tuple[int, int]] = set()
    edges: list[WeightedEdge] = []
    while len(edges) < edge_count:
        source = rng.randrange(node_count)
        target = rng.randrange(node_count - 1)
        if target >= source:
            target += 1
        if source > target:
            source, target = target, source
        key = (source, target)
        if key in seen:
            continue
        seen.add(key)
        edges.append(WeightedEdge(source, target, 1.0))
    return edges


def read_network(path: Path, max_edges: int | None) -> tuple[list[WeightedEdge], int]:
    edges: list[WeightedEdge] = []
    nodes: set[int] = set()
    with path.open("r", encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        required = ["source_protein_index", "target_protein_index"]
        missing = [field for field in required if field not in header]
        if missing:
            raise ValueError(f"Missing fields in {path}: {', '.join(missing)}")
        index = {field: header.index(field) for field in header}
        for raw_line in handle:
            if max_edges is not None and len(edges) >= max_edges:
                break
            if not raw_line.strip():
                continue
            fields = raw_line.rstrip("\n").split("\t")
            source = int(fields[index["source_protein_index"]])
            target = int(fields[index["target_protein_index"]])
            nodes.add(source)
            nodes.add(target)
            edges.append(WeightedEdge(source, target, 1.0))
    return edges, len(nodes)


def benchmark_one(function: ComponentFunction, edges: list[WeightedEdge]) -> BenchmarkResult:
    gc.collect()
    tracemalloc.start()
    started = time.perf_counter()
    components = function(edges)
    seconds = time.perf_counter() - started
    _current, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    result_hash = summarize_components(components)
    component_count = len(components)
    del components
    gc.collect()
    return BenchmarkResult(seconds, peak / (1024 * 1024), component_count, result_hash)


def summarize_components(components: list[set[int]]) -> int:
    result_hash = 0
    for component in components:
        component_hash = 0
        for node in sorted(component):
            component_hash = (component_hash * 1000003 + node) & 0xFFFFFFFFFFFFFFFF
        result_hash = (result_hash * 1000003 + len(component) * 65537 + component_hash) & 0xFFFFFFFFFFFFFFFF
    return result_hash


if __name__ == "__main__":
    raise SystemExit(main())
