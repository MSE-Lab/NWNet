from __future__ import annotations

import random
import tempfile
import sys
import types
import unittest
from pathlib import Path
from unittest.mock import patch

from nwnet.core.io_utils import write_json
from nwnet.mcl.adaptive import adaptive_inflation, decide_cc_action, genome_coverage_metrics
from nwnet.mcl.graph_io import MclEdge, read_clusters
from nwnet.mcl.louvain import derive_seed, density, louvain_communities, modularity
from nwnet.mcl.mcl_runner import run_mcl
from nwnet.mcl.pipeline import run_pipeline
from nwnet.parameters import MclParameters


class Stage3Tests(unittest.TestCase):
    def test_adaptive_inflation_uses_copy_number_ratio_model(self) -> None:
        self.assertEqual(adaptive_inflation(1.0, 1.2, 2.4, 2.0), 1.2)
        self.assertEqual(adaptive_inflation(1.5, 1.2, 2.4, 2.0), 1.8)
        self.assertEqual(adaptive_inflation(1.8, 1.2, 2.4, 2.0), 2.16)
        self.assertEqual(adaptive_inflation(2.0, 1.2, 2.4, 2.0), 2.4)
        self.assertEqual(adaptive_inflation(3.0, 1.2, 2.4, 2.0), 2.4)
        self.assertEqual(adaptive_inflation(0.5, 1.2, 2.4, 2.0), 1.2)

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

    def test_louvain_seeds_the_igraph_random_generator(self) -> None:
        # python-igraph keeps a process-wide RNG; it must be seeded from --seed so
        # that adaptive MCL results are reproducible across runs.
        edges = [
            MclEdge(0, 1, 1.0),
            MclEdge(1, 2, 1.0),
            MclEdge(0, 2, 1.0),
            MclEdge(3, 4, 1.0),
            MclEdge(4, 5, 1.0),
            MclEdge(3, 5, 1.0),
            MclEdge(2, 3, 0.1),
        ]
        nodes = {0, 1, 2, 3, 4, 5}
        generators: list[object] = []
        with fake_igraph(generators):
            louvain_communities(edges, nodes, seed=7)
        self.assertEqual(len(generators), 2)
        self.assertIsInstance(generators[0], random.Random)
        self.assertIs(generators[1], random)
        expected = random.Random(derive_seed(7, nodes))
        self.assertEqual(generators[0].random(), expected.random())

    def test_derive_seed_depends_on_seed_and_component(self) -> None:
        self.assertEqual(derive_seed(7, {0, 1, 2}), derive_seed(7, {0, 1, 2}))
        self.assertNotEqual(derive_seed(7, {0, 1, 2}), derive_seed(8, {0, 1, 2}))
        self.assertNotEqual(derive_seed(7, {0, 1, 2}), derive_seed(7, {0, 1, 3}))

    def test_decide_cc_action_forwards_seed_to_louvain(self) -> None:
        captured: dict[str, object] = {}

        def fake_louvain(edges, nodes, seed=42):
            captured["seed"] = seed
            return [set(nodes)]

        with patch("nwnet.mcl.adaptive.louvain_communities", side_effect=fake_louvain):
            with patch("nwnet.mcl.adaptive.modularity", return_value=0.0):
                decide_cc_action(
                    cc_id=0,
                    nodes=set(range(12)),
                    edges=[MclEdge(i, i + 1, 1.0) for i in range(11)],
                    min_cc_size=10,
                    modularity_threshold=0.3,
                    default_inflation=1.2,
                    inflation_min=1.2,
                    inflation_max=2.4,
                    seed=123,
                )
        self.assertEqual(captured["seed"], 123)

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

    def test_genome_coverage_metrics_clean_single_copy(self) -> None:
        # 8 genomes, each contributing exactly one protein -> full coverage, fully single-copy.
        protein_to_genome = [0, 1, 2, 3, 4, 5, 6, 7]
        coverage_fraction, single_copy_fraction, copy_number_ratio = genome_coverage_metrics(
            nodes={0, 1, 2, 3, 4, 5, 6, 7},
            protein_to_genome=protein_to_genome,
            genome_count=8,
        )
        self.assertEqual(coverage_fraction, 1.0)
        self.assertEqual(single_copy_fraction, 1.0)
        self.assertEqual(copy_number_ratio, 1.0)

    def test_genome_coverage_metrics_with_expansions(self) -> None:
        # 8 genomes, 5 of which contribute 2 proteins each (paralog expansion).
        protein_to_genome = [0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 6, 7]
        coverage_fraction, single_copy_fraction, copy_number_ratio = genome_coverage_metrics(
            nodes=set(range(13)),
            protein_to_genome=protein_to_genome,
            genome_count=8,
        )
        self.assertEqual(coverage_fraction, 1.0)
        self.assertAlmostEqual(single_copy_fraction, 3 / 8)
        self.assertAlmostEqual(copy_number_ratio, 13 / 8)

    def test_genome_coverage_metrics_disabled_without_mapping(self) -> None:
        coverage_fraction, single_copy_fraction, copy_number_ratio = genome_coverage_metrics(
            nodes={0, 1},
            protein_to_genome=None,
            genome_count=8,
        )
        self.assertEqual(coverage_fraction, 0.0)
        self.assertEqual(single_copy_fraction, 0.0)
        self.assertEqual(copy_number_ratio, 1.0)

    def test_decision_overrides_core_single_copy_cc_without_louvain(self) -> None:
        # 10 proteins each from a distinct genome, all genomes covered, all single-copy:
        # should be classified as a core single-copy family and bypass Louvain entirely,
        # even though the CC is large enough to normally trigger adaptive analysis.
        nodes = set(range(10))
        protein_to_genome = list(range(10))
        with patch("nwnet.mcl.adaptive.louvain_communities", side_effect=AssertionError("Louvain should not run")):
            decision = decide_cc_action(
                cc_id=0,
                nodes=nodes,
                edges=[MclEdge(i, (i + 1) % 10, 0.01) for i in range(10)],
                min_cc_size=10,
                modularity_threshold=0.3,
                default_inflation=1.2,
                inflation_min=1.2,
                inflation_max=2.4,
                protein_to_genome=protein_to_genome,
                genome_count=10,
                genome_coverage_threshold=0.9,
                single_copy_threshold=0.9,
            )
        self.assertEqual(decision.mcl_action, "core_single_copy_override")
        self.assertEqual(decision.inflation, 1.2)
        self.assertEqual(decision.genome_coverage_fraction, 1.0)
        self.assertEqual(decision.single_copy_fraction, 1.0)

    def test_decision_falls_back_to_louvain_when_expansion_detected(self) -> None:
        # Same size CC, but half the genomes contribute 2 copies: should not be overridden,
        # and instead proceeds to the normal Louvain-based adaptive logic.
        nodes = set(range(10))
        protein_to_genome = [0, 0, 1, 1, 2, 2, 3, 3, 4, 4]
        decision = decide_cc_action(
            cc_id=0,
            nodes=nodes,
            edges=[MclEdge(i, (i + 1) % 10, 0.01) for i in range(10)],
            min_cc_size=10,
            modularity_threshold=0.3,
            default_inflation=1.2,
            inflation_min=1.2,
            inflation_max=2.4,
            protein_to_genome=protein_to_genome,
            genome_count=5,
            genome_coverage_threshold=0.9,
            single_copy_threshold=0.9,
        )
        self.assertNotEqual(decision.mcl_action, "core_single_copy_override")
        self.assertEqual(decision.genome_coverage_fraction, 1.0)
        self.assertEqual(decision.single_copy_fraction, 0.0)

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

    def test_global_pipeline_uses_threads_as_mcl_threads(self) -> None:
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
                        threads=8,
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
                            threads=8,
                        )
                    )

            self.assertEqual(summary["cluster_count"], 1)
            self.assertEqual(mocked_run.call_args.kwargs["threads"], 8)
            self.assertEqual(mocked_run.call_args.args[0], output_dir / "global" / "input_network.tsv")

    def test_adaptive_pipeline_applies_core_single_copy_override_end_to_end(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            network = root / "optimized_network.tsv"
            proteins_tsv = root / "proteins.tsv"
            output_dir = root / "mcl"
            # Two triangles weakly connected: on pure topology this would be split by
            # Louvain (as in test_igraph_louvain_modularity_detects_two_blocks), but every
            # protein here belongs to a distinct genome (6 genomes, all single-copy), so the
            # genome coverage override should keep the whole CC as one cluster and never call
            # Louvain at all.
            network.write_text(
                "source_protein_index\ttarget_protein_index\tfinal_weight\n"
                "0\t1\t1.0\n"
                "1\t2\t1.0\n"
                "0\t2\t1.0\n"
                "3\t4\t1.0\n"
                "4\t5\t1.0\n"
                "3\t5\t1.0\n"
                "2\t3\t0.1\n",
                encoding="utf-8",
            )
            proteins_tsv.write_text(
                "protein_index\tprotein_id\tgenome_index\tgenome_id\tlocal_protein_id\n"
                + "".join(f"{i}\tp{i}\t{i}\tg{i}\tORF_{i}\n" for i in range(6)),
                encoding="utf-8",
            )

            with patch("nwnet.mcl.pipeline.run_mcl_from_abc", return_value=[[0, 1, 2, 3, 4, 5]]):
                with patch("nwnet.mcl.adaptive.louvain_communities", side_effect=AssertionError("Louvain should not run")):
                    summary = run_pipeline(
                        MclParameters(
                            input_network=network,
                            output_dir=output_dir,
                            mcl_mode="adaptive",
                            min_cc_size_for_adaptive_mcl=6,
                            proteins_tsv=proteins_tsv,
                        )
                    )

            self.assertEqual(summary["cluster_count"], 1)
            self.assertEqual(summary["core_single_copy_override_cc_count"], 1)
            clusters = read_clusters(output_dir / "adaptive" / "clusters.tsv")
            self.assertEqual(clusters, [[0, 1, 2, 3, 4, 5]])
            metrics_text = (output_dir / "metrics" / "adaptive_cc_metrics.tsv").read_text(encoding="utf-8")
            self.assertIn("core_single_copy_override", metrics_text)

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


def fake_igraph(seeds_seen: list[object] | None = None):
    def set_random_number_generator(generator: object) -> None:
        if seeds_seen is not None:
            seeds_seen.append(generator)

    module = types.SimpleNamespace(
        Graph=FakeGraph,
        set_random_number_generator=set_random_number_generator,
    )
    return patch.dict(sys.modules, {"igraph": module})
