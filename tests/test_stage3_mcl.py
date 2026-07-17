from __future__ import annotations

import tempfile
import sys
import types
import unittest
from pathlib import Path
from unittest.mock import patch

from nwnet.core.io_utils import write_json
from nwnet.mcl.adaptive import adaptive_inflation, decide_cc_action
from nwnet.mcl.graph_io import MclEdge, read_clusters
from nwnet.mcl.louvain import density, louvain_communities, modularity
from nwnet.mcl.mcl_runner import run_mcl
from nwnet.mcl.pipeline import run_pipeline
from nwnet.parameters import MclParameters


class Stage3Tests(unittest.TestCase):
    def test_adaptive_inflation_uses_density_square_root_model(self) -> None:
        self.assertEqual(adaptive_inflation(1.0, 1.2, 2.4), 1.2)
        self.assertEqual(adaptive_inflation(0.25, 1.2, 2.4), 1.8)
        self.assertEqual(adaptive_inflation(0.04, 1.2, 2.4), 2.16)
        self.assertEqual(adaptive_inflation(0.0, 1.2, 2.4), 2.4)

    def test_density_is_unweighted(self) -> None:
        self.assertEqual(density(4, 3), 0.5)

    def test_igraph_louvain_modularity_detects_two_blocks(self) -> None:
        edges = [
            MclEdge(0, 1, 1.0),
            MclEdge(1, 2, 1.0),
            MclEdge(0, 2, 1.0),
            MclEdge(3, 4, 1.0),
            MclEdge(4, 5, 1.0),
            MclEdge(3, 5, 1.0),
            MclEdge(2, 3, 0.1),
        ]
        with fake_igraph():
            communities = louvain_communities(edges, {0, 1, 2, 3, 4, 5})
            q_value = modularity(edges, communities)
        self.assertGreater(q_value, 0.3)

    def test_decision_skips_small_cc(self) -> None:
        decision = decide_cc_action(
            cc_id=0,
            nodes={0, 1},
            edges=[MclEdge(0, 1, 1.0)],
            min_cc_size=10,
            modularity_threshold=0.3,
            default_inflation=1.2,
            inflation_min=1.2,
            inflation_max=2.4,
        )
        self.assertEqual(decision.mcl_action, "skip_small_cc")
        self.assertEqual(decision.inflation, 1.2)
        self.assertEqual(decision.node_count, 2)
        self.assertFalse(hasattr(decision, "nodes"))

    def test_adaptive_pipeline_outputs_small_cc_clusters_without_external_mcl(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            network = root / "optimized_network.tsv"
            output_dir = root / "mcl"
            network.write_text(
                "source_protein_index\ttarget_protein_index\tfinal_weight\n"
                "0\t1\t0.5\n"
                "2\t3\t0.4\n",
                encoding="utf-8",
            )

            summary = run_pipeline(
                MclParameters(
                    input_network=network,
                    output_dir=output_dir,
                    mcl_mode="adaptive",
                    min_cc_size_for_adaptive_mcl=10,
                )
            )

            self.assertEqual(summary["cluster_count"], 2)
            clusters = read_clusters(output_dir / "adaptive" / "clusters.tsv")
            self.assertEqual(clusters, [[0, 1], [2, 3]])
            self.assertTrue((output_dir / "metrics" / "adaptive_cc_metrics.tsv").exists())
            self.assertTrue((output_dir / "metrics" / "mcl_metrics.json").exists())

    def test_adaptive_pipeline_recomputes_stale_cached_job(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            network = root / "optimized_network.tsv"
            output_dir = root / "mcl"
            network.write_text(
                "source_protein_index\ttarget_protein_index\tfinal_weight\n"
                "0\t1\t0.5\n",
                encoding="utf-8",
            )

            stale_job_dir = output_dir / "adaptive_jobs" / "cc_00000"
            stale_job_dir.mkdir(parents=True, exist_ok=True)
            write_json(
                stale_job_dir / "status.json",
                {
                    "cc_id": 0,
                    "inflation": 1.2,
                    "mcl_action": "default_inflation",
                    "status": "done",
                    "clusters_file": "clusters.tsv",
                    "cluster_count": 1,
                },
            )
            (stale_job_dir / "clusters.tsv").write_text(
                "cluster_id\tprotein_index\n0\t99\n",
                encoding="utf-8",
            )

            with fake_igraph():
                with patch("nwnet.mcl.pipeline.run_mcl_from_abc", return_value=[[0, 1]]) as mocked_run_mcl:
                    summary = run_pipeline(
                        MclParameters(
                            input_network=network,
                            output_dir=output_dir,
                            mcl_mode="adaptive",
                            min_cc_size_for_adaptive_mcl=2,
                        )
                    )

            self.assertEqual(summary["cluster_count"], 1)
            self.assertTrue(mocked_run_mcl.called)
            self.assertEqual(read_clusters(output_dir / "adaptive" / "clusters.tsv"), [[0, 1]])

    def test_mcl_runner_passes_thread_count(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)

            def fake_run(command, text, capture_output, check):
                output_path = Path(command[command.index("-o") + 1])
                output_path.write_text("0 1\n", encoding="utf-8")
                return types.SimpleNamespace(returncode=0, stderr="", stdout="")

            with patch("subprocess.run", side_effect=fake_run) as run:
                clusters = run_mcl([MclEdge(0, 1, 1.0)], root, "mcl", 1.2, threads=6)

            command = run.call_args.args[0]
            self.assertEqual(clusters, [[0, 1]])
            self.assertIn("-te", command)
            self.assertEqual(command[command.index("-te") + 1], "6")

    def test_global_pipeline_uses_cpus_as_mcl_threads(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            network = root / "optimized_network.tsv"
            output_dir = root / "mcl"
            network.write_text(
                "source_protein_index\ttarget_protein_index\tfinal_weight\n"
                "0\t1\t0.5\n",
                encoding="utf-8",
            )

            with patch("nwnet.mcl.pipeline.run_mcl_from_abc", return_value=[[0, 1]]) as mocked_run_mcl:
                summary = run_pipeline(
                    MclParameters(
                        input_network=network,
                        output_dir=output_dir,
                        mcl_mode="global",
                        cpus=8,
                    )
                )

            self.assertEqual(summary["cluster_count"], 1)
            self.assertEqual(mocked_run_mcl.call_args.kwargs["threads"], 8)

    def test_global_pipeline_streams_abc_without_loading_edges(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            network = root / "optimized_network.tsv"
            output_dir = root / "mcl"
            network.write_text(
                "source_protein_index\ttarget_protein_index\tfinal_weight\n"
                "0\t1\t0.5\n",
                encoding="utf-8",
            )

            with patch("nwnet.mcl.pipeline.read_optimized_network", side_effect=AssertionError("loaded edge list")):
                with patch("nwnet.mcl.pipeline.run_mcl_from_abc", return_value=[[0, 1]], create=True) as mocked_run:
                    summary = run_pipeline(
                        MclParameters(
                            input_network=network,
                            output_dir=output_dir,
                            mcl_mode="global",
                            cpus=8,
                        )
                    )

            self.assertEqual(summary["cluster_count"], 1)
            self.assertEqual(mocked_run.call_args.kwargs["threads"], 8)
            self.assertEqual(mocked_run.call_args.args[0], output_dir / "global" / "input_network.tsv")

    def test_adaptive_pipeline_streams_components_without_loading_all_edges(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            network = root / "optimized_network.tsv"
            output_dir = root / "mcl"
            network.write_text(
                "source_protein_index\ttarget_protein_index\tfinal_weight\n"
                "0\t1\t0.5\n"
                "2\t3\t0.4\n",
                encoding="utf-8",
            )

            with patch("nwnet.mcl.pipeline.read_optimized_network", side_effect=AssertionError("loaded edge list")):
                with patch("nwnet.mcl.pipeline.component_edge_lists", side_effect=AssertionError("materialized all component edge lists")):
                    summary = run_pipeline(
                        MclParameters(
                            input_network=network,
                            output_dir=output_dir,
                            mcl_mode="adaptive",
                            min_cc_size_for_adaptive_mcl=10,
                        )
                    )

            self.assertEqual(summary["cluster_count"], 2)


if __name__ == "__main__":
    unittest.main()


class FakeEdgeSeq:
    def __init__(self) -> None:
        self.values: dict[str, list[float]] = {}

    def __setitem__(self, key: str, value: list[float]) -> None:
        self.values[key] = value

    def __getitem__(self, key: str) -> list[float]:
        return self.values[key]


class FakeGraph:
    def __init__(self, n: int, edges: list[tuple[int, int]], directed: bool = False) -> None:
        self.n = n
        self.edges = edges
        self.directed = directed
        self.es = FakeEdgeSeq()

    def ecount(self) -> int:
        return len(self.edges)

    def community_multilevel(self, weights: list[float]) -> list[list[int]]:
        if self.n == 6:
            return [[0, 1, 2], [3, 4, 5]]
        return [list(range(self.n))]

    def modularity(self, membership: list[int], weights: list[float]) -> float:
        return 0.42 if len(set(membership)) > 1 else 0.0


def fake_igraph():
    module = types.SimpleNamespace(Graph=FakeGraph)
    return patch.dict(sys.modules, {"igraph": module})
