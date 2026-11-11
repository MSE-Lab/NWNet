from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from nwnet.alignment import get_backend
from nwnet.core.io_utils import write_json
from nwnet.network_optimization.base_filters import (
    _genome_indexes_by_protein,
    _record_best,
    apply_base_filter,
    deduplicate_undirected_edges,
    write_base_filter_from_file,
    write_rbh_filter_from_alignment_jobs,
)
from nwnet.network_optimization.graph_io import EdgeRecord, ProteinInfo
from nwnet.network_optimization.graph_utils import (
    connected_components,
    connected_components_bfs,
    connected_components_union_find,
    jaccard_update,
    jaccard_update_by_connected_component,
    jaccard_update_sorted_adjacency,
)
from nwnet.parameters import NetworkOptimizationParameters
from nwnet.network_optimization.jobs import CcPairJob, is_job_complete, write_done_status
from nwnet.network_optimization.pipeline import (
    cc_fasta_status_path,
    is_cc_fasta_current,
    run_pipeline,
)
from nwnet.stage_runner import network_optimization_parameters_from_json
from nwnet.network_optimization.meta_graph import MetaComponentInfo, direct_cc_pair_jobs
from nwnet.network_optimization.representatives import component_infos, select_representatives


class Stage2Tests(unittest.TestCase):
    def test_is_database_current_requires_both_the_database_file_and_a_matching_sidecar(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            db_prefix = Path(tmp) / "cc_0"
            backend = get_backend("diamond")
            write_json(backend.database_status_path(db_prefix), {"status": "done", "signature": "sig"})
            self.assertFalse(backend.is_database_current(db_prefix, "sig"))
            db_prefix.with_suffix(".dmnd").write_text("", encoding="utf-8")
            self.assertTrue(backend.is_database_current(db_prefix, "sig"))
            self.assertFalse(backend.is_database_current(db_prefix, "other"))

    def test_in_memory_and_streaming_base_filters_agree(self) -> None:
        proteins = {
            0: ProteinInfo(0, "G1|a", 0, "G1", "a"),
            1: ProteinInfo(1, "G2|b", 1, "G2", "b"),
            2: ProteinInfo(2, "G2|c", 1, "G2", "c"),
            3: ProteinInfo(3, "G3|d", 2, "G3", "d"),
        }
        edges = [
            EdgeRecord(0, 1, 0.9, identity=90, coverage=1.0, evalue=1e-50, bitscore=200),
            EdgeRecord(1, 0, 0.9, identity=90, coverage=1.0, evalue=1e-50, bitscore=200),
            EdgeRecord(0, 2, 0.4, identity=40, coverage=1.0, evalue=1e-10, bitscore=80),
            EdgeRecord(2, 0, 0.4, identity=40, coverage=1.0, evalue=1e-10, bitscore=80),
            EdgeRecord(0, 3, 0.7, identity=70, coverage=1.0, evalue=1e-30, bitscore=150),
            EdgeRecord(3, 0, 0.7, identity=70, coverage=1.0, evalue=1e-30, bitscore=150),
            EdgeRecord(1, 2, 0.8, identity=80, coverage=1.0, evalue=1e-40, bitscore=180),
        ]
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            network = root / "initial_network.tsv"
            rows = ["source_protein_index\ttarget_protein_index\tweight\tidentity\tcoverage\tevalue\tbitscore"]
            rows += [
                f"{e.source}\t{e.target}\t{e.weight}\t{e.identity}\t{e.coverage}\t{e.evalue}\t{e.bitscore}"
                for e in edges
            ]
            network.write_text("\n".join(rows) + "\n", encoding="utf-8")
            for method in ("RBH", "cutoff", "GBR", "GBR_MAD"):
                with self.subTest(method=method):
                    in_memory = sorted(
                        (edge.source, edge.target, round(edge.weight, 6))
                        for edge in apply_base_filter(edges, proteins, method, min_weight=0.5)
                    )
                    output = root / f"base_{method}.tsv"
                    count = write_base_filter_from_file(network, output, proteins, method, min_weight=0.5)
                    streamed = sorted(
                        (int(a), int(b), round(float(w), 6))
                        for a, b, w in (
                            line.split("\t") for line in output.read_text(encoding="utf-8").splitlines()[1:]
                        )
                    )
                    self.assertEqual(in_memory, streamed)
                    self.assertEqual(count, len(in_memory))

    def test_deduplicate_keeps_max_weight_undirected_edge(self) -> None:
        edges = [
            EdgeRecord(2, 1, 0.3, identity=30),
            EdgeRecord(1, 2, 0.5, identity=50),
            EdgeRecord(1, 1, 0.9, identity=90),
        ]
        deduplicated = deduplicate_undirected_edges(edges)
        self.assertEqual(len(deduplicated), 1)
        self.assertEqual(deduplicated[0].source, 1)
        self.assertEqual(deduplicated[0].target, 2)
        self.assertEqual(deduplicated[0].weight, 0.5)

    def test_rbh_retains_tied_bidirectional_best_hits_from_alignment_jobs(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            alignments_dir = root / "alignments"
            output_path = root / "base_network.tsv"
            _write_comparison_manifest(root / "comparison_jobs.tsv", [(0, 1), (1, 0)])
            _write_job_hits(
                alignments_dir / "0__1" / "hits.tsv",
                [
                    (0, 2, 0, 1, 0.9),
                    (0, 3, 0, 1, 0.9),
                    (1, 2, 0, 1, 0.2),
                    (1, 3, 0, 1, 0.8),
                ],
            )
            _write_job_hits(
                alignments_dir / "1__0" / "hits.tsv",
                [
                    (2, 0, 1, 0, 0.9),
                    (3, 0, 1, 0, 0.9),
                ],
            )

            count = write_rbh_filter_from_alignment_jobs(
                root / "comparison_jobs.tsv",
                alignments_dir,
                output_path,
            )

            self.assertEqual(count, 2)
            self.assertIn("0\t2\t0.9\n", output_path.read_text(encoding="utf-8"))
            self.assertIn("0\t3\t0.9\n", output_path.read_text(encoding="utf-8"))

    def test_rbh_rejects_one_way_hits_from_alignment_jobs(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            alignments_dir = root / "alignments"
            output_path = root / "base_network.tsv"
            _write_comparison_manifest(root / "comparison_jobs.tsv", [(0, 1), (1, 0)])
            _write_job_hits(alignments_dir / "0__1" / "hits.tsv", [(0, 1, 0, 1, 0.9)])
            _write_job_hits(alignments_dir / "1__0" / "hits.tsv", [])

            count = write_rbh_filter_from_alignment_jobs(
                root / "comparison_jobs.tsv",
                alignments_dir,
                output_path,
            )

            self.assertEqual(count, 0)

    def test_in_memory_rbh_filter_is_available_for_small_genome_count(self) -> None:
        proteins = _proteins([0, 1])
        edges = [
            EdgeRecord(0, 1, 0.9),
            EdgeRecord(1, 0, 0.9),
        ]

        rbh = apply_base_filter(edges, proteins, "RBH", min_weight=0.2)

        self.assertEqual({edge.key(): edge.weight for edge in rbh}, {(0, 1): 0.9})

    def test_file_rbh_filter_is_available_for_small_genome_count(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            input_path = root / "initial.tsv"
            output_path = root / "base_network.tsv"
            input_path.write_text(
                "source_protein_index\ttarget_protein_index\tweight\tidentity\tcoverage\tevalue\tbitscore\n"
                "0\t1\t0.9\t90\t1\t1e-20\t100\n"
                "1\t0\t0.9\t90\t1\t1e-20\t100\n",
                encoding="utf-8",
            )

            count = write_base_filter_from_file(input_path, output_path, _proteins([0, 1]), "RBH", min_weight=0.2)

            self.assertEqual(count, 1)
            self.assertIn("0\t1\t0.9\n", output_path.read_text(encoding="utf-8"))

    def test_file_rbh_filter_requires_job_based_for_large_genome_count(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            input_path = root / "initial.tsv"
            output_path = root / "base_network.tsv"
            input_path.write_text(
                "source_protein_index\ttarget_protein_index\tweight\tidentity\tcoverage\tevalue\tbitscore\n"
                "0\t1\t0.9\t90\t1\t1e-20\t100\n"
                "1\t0\t0.9\t90\t1\t1e-20\t100\n",
                encoding="utf-8",
            )

            with self.assertRaisesRegex(ValueError, "more than 500 genomes"):
                write_base_filter_from_file(input_path, output_path, _proteins(list(range(501))), "RBH", min_weight=0.2)

    def test_best_hit_storage_uses_scalar_until_tie(self) -> None:
        best_weight: dict[int, float] = {}
        directed_hits: dict[int, object] = {}

        _record_best(0, 2, 1, 0.9, best_weight, directed_hits)
        self.assertEqual(directed_hits[next(iter(directed_hits))], 2)

        _record_best(0, 3, 1, 0.9, best_weight, directed_hits)
        self.assertEqual(directed_hits[next(iter(directed_hits))], (2, 3))

    def test_genome_index_lookup_uses_list_for_dense_protein_indexes(self) -> None:
        lookup = _genome_indexes_by_protein(_proteins([0, 1, 1]))

        self.assertIsInstance(lookup, list)
        self.assertEqual(lookup[2], 1)

    def test_genome_index_lookup_uses_dict_for_sparse_protein_indexes(self) -> None:
        proteins = {
            0: ProteinInfo(0, "G0|p0", 0, "G0", "p0"),
            100: ProteinInfo(100, "G1|p100", 1, "G1", "p100"),
        }

        lookup = _genome_indexes_by_protein(proteins)

        self.assertIsInstance(lookup, dict)
        self.assertEqual(lookup[100], 1)

    def test_rbh_can_be_written_from_completed_genome_pair_jobs(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            alignments_dir = root / "alignments"
            output_path = root / "base_network.tsv"
            _write_comparison_manifest(
                root / "comparison_jobs.tsv",
                [(0, 1), (1, 0)],
            )
            _write_job_hits(
                alignments_dir / "0__1" / "hits.tsv",
                [
                    (0, 2, 0, 1, 0.9),
                    (0, 3, 0, 1, 0.9),
                    (1, 2, 0, 1, 0.7),
                ],
            )
            _write_job_hits(
                alignments_dir / "1__0" / "hits.tsv",
                [
                    (2, 0, 1, 0, 0.8),
                    (3, 0, 1, 0, 0.9),
                    (2, 1, 1, 0, 0.6),
                ],
            )

            count = write_rbh_filter_from_alignment_jobs(
                root / "comparison_jobs.tsv",
                alignments_dir,
                output_path,
                parallel_jobs=2,
            )

            self.assertEqual(count, 2)
            self.assertEqual(
                output_path.read_text(encoding="utf-8"),
                "source_protein_index\ttarget_protein_index\tweight\n"
                "0\t2\t0.9\n"
                "0\t3\t0.9\n",
            )

    def test_gbr_uses_query_specific_rbh_thresholds(self) -> None:
        proteins = _proteins([0, 0, 1, 1, 2])
        edges = [
            EdgeRecord(0, 2, 0.8),
            EdgeRecord(2, 0, 0.8),
            EdgeRecord(0, 4, 0.5),
            EdgeRecord(4, 0, 0.5),
            EdgeRecord(1, 3, 0.9),
            EdgeRecord(3, 1, 0.9),
            EdgeRecord(0, 3, 0.6),
            EdgeRecord(3, 0, 0.6),
            EdgeRecord(1, 2, 0.6),
            EdgeRecord(2, 1, 0.6),
        ]

        filtered = apply_base_filter(edges, proteins, "GBR", min_weight=0.2)

        self.assertEqual({edge.key() for edge in filtered}, {(0, 2), (0, 3), (0, 4), (1, 3)})

    def test_gbr_deduplicates_retained_edges_without_materializing_retained_list(self) -> None:
        proteins = _proteins([0, 1, 2])
        edges = [
            EdgeRecord(0, 1, 0.8),
            EdgeRecord(1, 0, 0.8),
            EdgeRecord(0, 2, 0.7),
            EdgeRecord(2, 0, 0.7),
        ]

        with patch(
            "nwnet.network_optimization.base_filters.deduplicate_undirected_edges",
            side_effect=AssertionError("GBR should deduplicate retained edges in one pass"),
        ):
            filtered = apply_base_filter(edges, proteins, "GBR", min_weight=0.2)

        self.assertEqual({edge.key(): edge.weight for edge in filtered}, {(0, 1): 0.8, (0, 2): 0.7})

    def test_gbr_zeroes_all_edges_for_query_without_any_rbh(self) -> None:
        proteins = _proteins([0, 1, 1, 1])
        edges = [
            EdgeRecord(0, 1, 0.9),
            EdgeRecord(0, 2, 0.85),
            EdgeRecord(0, 3, 0.1),
        ]

        filtered = apply_base_filter(edges, proteins, "GBR", min_weight=0.2)

        self.assertEqual(filtered, [])

    def test_gbr_mad_keeps_dense_edges_and_drops_outlier_for_query_without_rbh(self) -> None:
        proteins = _proteins([0, 1, 1, 1])
        edges = [
            EdgeRecord(0, 1, 0.9),
            EdgeRecord(0, 2, 0.85),
            EdgeRecord(0, 3, 0.1),
        ]

        filtered = apply_base_filter(edges, proteins, "GBR_MAD", min_weight=0.2)

        self.assertEqual({edge.key() for edge in filtered}, {(0, 1), (0, 2)})

    def test_gbr_mad_preserves_gbr_behavior_for_queries_with_rbh(self) -> None:
        proteins = _proteins([0, 0, 1, 1, 2])
        edges = [
            EdgeRecord(0, 2, 0.8),
            EdgeRecord(2, 0, 0.8),
            EdgeRecord(0, 4, 0.5),
            EdgeRecord(4, 0, 0.5),
            EdgeRecord(1, 3, 0.9),
            EdgeRecord(3, 1, 0.9),
            EdgeRecord(0, 3, 0.6),
            EdgeRecord(3, 0, 0.6),
            EdgeRecord(1, 2, 0.6),
            EdgeRecord(2, 1, 0.6),
        ]

        gbr_filtered = apply_base_filter(edges, proteins, "GBR", min_weight=0.2)
        gbr_mad_filtered = apply_base_filter(edges, proteins, "GBR_MAD", min_weight=0.2)

        self.assertEqual(
            {edge.key() for edge in gbr_filtered},
            {edge.key() for edge in gbr_mad_filtered},
        )

    def test_representatives_are_selected_by_weighted_degree_layers(self) -> None:
        edges = [
            EdgeRecord(0, 1, 1.0),
            EdgeRecord(0, 2, 1.0),
            EdgeRecord(3, 4, 0.2),
            EdgeRecord(4, 5, 0.2),
        ]
        components = component_infos(connected_components(edges), edges)
        reps = select_representatives(components, edges, min_cc_size=1, min_representatives=1, max_representatives=2)
        selected = {(rep.cc_id, rep.protein_index) for rep in reps}
        self.assertIn((0, 0), selected)
        self.assertEqual(len(reps), 4)

    def test_union_find_connected_components_match_bfs_order(self) -> None:
        edges = [
            EdgeRecord(10, 11, 1.0),
            EdgeRecord(11, 12, 1.0),
            EdgeRecord(0, 1, 1.0),
            EdgeRecord(1, 2, 1.0),
            EdgeRecord(5, 6, 1.0),
            EdgeRecord(6, 7, 1.0),
            EdgeRecord(7, 5, 1.0),
        ]

        self.assertEqual(connected_components_union_find(edges), connected_components_bfs(edges))

    def test_connected_components_default_uses_union_find_without_adjacency(self) -> None:
        edges = [
            EdgeRecord(0, 1, 1.0),
            EdgeRecord(2, 3, 1.0),
        ]

        def fail_if_bfs_builds_adjacency(_edges):
            raise AssertionError("default connected_components should not build adjacency")

        import nwnet.network_optimization.graph_utils as graph_utils

        original = graph_utils.build_adjacency
        graph_utils.build_adjacency = fail_if_bfs_builds_adjacency
        try:
            self.assertEqual(connected_components(edges), [{0, 1}, {2, 3}])
        finally:
            graph_utils.build_adjacency = original

    def test_jaccard_updates_weight_without_normalization(self) -> None:
        updated = jaccard_update(
            [
                EdgeRecord(0, 1, 1.0),
                EdgeRecord(0, 2, 1.0),
                EdgeRecord(1, 2, 1.0),
            ]
        )
        weights = {edge.key(): edge.weight for edge in updated}
        self.assertAlmostEqual(weights[(0, 1)], 1.3333333333333333)

    def test_sorted_adjacency_jaccard_matches_set_implementation(self) -> None:
        edges = [
            EdgeRecord(0, 1, 1.0),
            EdgeRecord(0, 2, 0.8),
            EdgeRecord(1, 2, 0.7),
            EdgeRecord(2, 3, 0.6),
            EdgeRecord(2, 3, 0.5),
            EdgeRecord(3, 4, 0.4),
        ]

        baseline = jaccard_update([EdgeRecord(edge.source, edge.target, edge.weight) for edge in edges])
        candidate = jaccard_update_sorted_adjacency(
            [EdgeRecord(edge.source, edge.target, edge.weight) for edge in edges]
        )

        self.assertEqual([(edge.source, edge.target) for edge in candidate], [(edge.source, edge.target) for edge in baseline])
        for expected, observed in zip(baseline, candidate):
            self.assertAlmostEqual(observed.weight, expected.weight)

    def test_componentwise_jaccard_matches_global_without_full_set_adjacency(self) -> None:
        edges = [
            EdgeRecord(0, 1, 1.0),
            EdgeRecord(0, 2, 0.8),
            EdgeRecord(1, 2, 0.7),
            EdgeRecord(3, 4, 0.6),
            EdgeRecord(3, 5, 0.5),
            EdgeRecord(4, 5, 0.4),
        ]
        baseline = jaccard_update([EdgeRecord(edge.source, edge.target, edge.weight) for edge in edges])

        with patch(
            "nwnet.network_optimization.graph_utils.build_adjacency",
            side_effect=AssertionError("componentwise Jaccard should not build one global set adjacency"),
        ):
            candidate = jaccard_update_by_connected_component(
                [EdgeRecord(edge.source, edge.target, edge.weight) for edge in edges]
            )

        self.assertEqual([(edge.source, edge.target) for edge in candidate], [(edge.source, edge.target) for edge in baseline])
        for expected, observed in zip(baseline, candidate):
            self.assertAlmostEqual(observed.weight, expected.weight)

    def test_componentwise_jaccard_parallel_matches_sequential(self) -> None:
        edges = [
            EdgeRecord(0, 1, 1.0),
            EdgeRecord(0, 2, 0.8),
            EdgeRecord(1, 2, 0.7),
            EdgeRecord(3, 4, 0.6),
            EdgeRecord(3, 5, 0.5),
            EdgeRecord(4, 5, 0.4),
            EdgeRecord(6, 7, 0.9),
        ]
        sequential = jaccard_update_by_connected_component(
            [EdgeRecord(e.source, e.target, e.weight) for e in edges], num_workers=1
        )
        parallel = jaccard_update_by_connected_component(
            [EdgeRecord(e.source, e.target, e.weight) for e in edges], num_workers=3
        )
        self.assertEqual(
            [(e.source, e.target) for e in parallel],
            [(e.source, e.target) for e in sequential],
        )
        for expected, observed in zip(sequential, parallel):
            self.assertAlmostEqual(observed.weight, expected.weight)

    def test_base_filter_returns_lightweight_edges(self) -> None:
        proteins = _proteins([0, 1])
        filtered = apply_base_filter(
            [EdgeRecord(0, 1, 0.9), EdgeRecord(1, 0, 0.8)],
            proteins,
            "cutoff",
            min_weight=0.2,
        )

        self.assertEqual(filtered[0].__class__.__name__, "WeightedEdge")
        self.assertFalse(hasattr(filtered[0], "identity"))

    def test_direct_cc_pair_jobs_use_only_representative_supported_pairs(self) -> None:
        meta_info = [
            MetaComponentInfo(
                meta_component_id=0,
                cc_ids={0, 1, 2, 3},
                protein_count=40,
                representative_edge_count=2,
                skipped=False,
                skip_reason="none",
            )
        ]
        bridge_edges = [EdgeRecord(0, 1, 0.9), EdgeRecord(1, 2, 0.8)]
        protein_to_cc = {0: 0, 1: 1, 2: 2, 3: 3}

        jobs = direct_cc_pair_jobs(meta_info, bridge_edges, protein_to_cc)

        self.assertEqual(jobs, [(0, 0, 1), (0, 1, 2)])

    def test_pipeline_writes_optimized_network_without_alignment_when_no_representatives(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            proteins_tsv = root / "proteins.tsv"
            initial_network = root / "initial.tsv"
            sequence_fasta = root / "protein_sequences.faa"
            output_dir = root / "network_optimization"
            proteins_tsv.write_text(
                "protein_index\tprotein_id\tgenome_index\tgenome_id\tlocal_protein_id\n"
                "0\tG1|a\t0\tG1\ta\n"
                "1\tG2|b\t1\tG2\tb\n"
                "2\tG1|c\t0\tG1\tc\n"
                "3\tG2|d\t1\tG2\td\n",
                encoding="utf-8",
            )
            initial_network.write_text(
                "source_protein_index\ttarget_protein_index\tweight\tidentity\tcoverage\tevalue\tbitscore\n"
                "0\t1\t0.5\t50\t1.0\t1e-20\t100\n"
                "2\t3\t0.4\t40\t1.0\t1e-10\t80\n",
                encoding="utf-8",
            )
            sequence_fasta.write_text(
                ">0|G1|a\nMMMM\n>1|G2|b\nMMMM\n>2|G1|c\nAAAA\n>3|G2|d\nAAAA\n",
                encoding="utf-8",
            )

            summary = run_pipeline(
                NetworkOptimizationParameters(
                    input_network=initial_network,
                    proteins_tsv=proteins_tsv,
                    sequence_fasta=sequence_fasta,
                    output_dir=output_dir,
                    network_method="cutoff",
                    min_cc_size_for_representatives=5,
                )
            )

            self.assertEqual(summary["optimized_edge_count"], 2)
            optimized = output_dir / "optimized_network.tsv"
            self.assertTrue(optimized.exists())
            self.assertIn("final_weight", optimized.read_text(encoding="utf-8"))
            metrics_path = output_dir / "metrics" / "network_optimization_metrics.json"
            self.assertTrue(metrics_path.exists())
            metrics = json.loads(metrics_path.read_text(encoding="utf-8"))
            self.assertNotIn("deduplicated_edge_count", metrics)

    def test_pipeline_uses_global_rbh_below_genome_threshold(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            proteins_tsv = root / "proteins.tsv"
            initial_network = root / "initial.tsv"
            sequence_fasta = root / "protein_sequences.faa"
            output_dir = root / "network_optimization"
            proteins_tsv.write_text(
                "protein_index\tprotein_id\tgenome_index\tgenome_id\tlocal_protein_id\n"
                "0\tG1|a\t0\tG1\ta\n"
                "1\tG2|b\t1\tG2\tb\n",
                encoding="utf-8",
            )
            initial_network.write_text(
                "source_protein_index\ttarget_protein_index\tweight\tidentity\tcoverage\tevalue\tbitscore\n"
                "0\t1\t0.5\t50\t1.0\t1e-20\t100\n"
                "1\t0\t0.5\t50\t1.0\t1e-20\t100\n",
                encoding="utf-8",
            )
            sequence_fasta.write_text(">0|G1|a\nMMMM\n>1|G2|b\nMMMM\n", encoding="utf-8")

            summary = run_pipeline(
                NetworkOptimizationParameters(
                    input_network=initial_network,
                    proteins_tsv=proteins_tsv,
                    sequence_fasta=sequence_fasta,
                    output_dir=output_dir,
                    network_method="RBH",
                    min_cc_size_for_representatives=5,
                )
            )

            self.assertEqual(summary["base_edge_count"], 1)
            self.assertIn("0\t1\t0.5\n", (output_dir / "base_network.tsv").read_text(encoding="utf-8"))

    def test_pipeline_requires_alignment_jobs_for_large_rbh(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            proteins_tsv = root / "proteins.tsv"
            initial_network = root / "initial.tsv"
            sequence_fasta = root / "protein_sequences.faa"
            output_dir = root / "network_optimization"
            _write_proteins_tsv(proteins_tsv, 501)
            initial_network.write_text(
                "source_protein_index\ttarget_protein_index\tweight\tidentity\tcoverage\tevalue\tbitscore\n"
                "0\t1\t0.5\t50\t1.0\t1e-20\t100\n"
                "1\t0\t0.5\t50\t1.0\t1e-20\t100\n",
                encoding="utf-8",
            )
            sequence_fasta.write_text(">0|G0|p0\nMMMM\n>1|G1|p1\nMMMM\n", encoding="utf-8")

            with self.assertRaisesRegex(ValueError, "more than 500 genomes"):
                run_pipeline(
                    NetworkOptimizationParameters(
                        input_network=initial_network,
                        proteins_tsv=proteins_tsv,
                        sequence_fasta=sequence_fasta,
                        output_dir=output_dir,
                        network_method="RBH",
                        min_cc_size_for_representatives=5,
                    )
                )

    def test_pipeline_writes_base_network_checkpoint_without_returning_base_edge_list(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            proteins_tsv = root / "proteins.tsv"
            initial_network = root / "initial.tsv"
            sequence_fasta = root / "protein_sequences.faa"
            output_dir = root / "network_optimization"
            proteins_tsv.write_text(
                "protein_index\tprotein_id\tgenome_index\tgenome_id\tlocal_protein_id\n"
                "0\tG1|a\t0\tG1\ta\n"
                "1\tG2|b\t1\tG2\tb\n",
                encoding="utf-8",
            )
            initial_network.write_text(
                "source_protein_index\ttarget_protein_index\tweight\tidentity\tcoverage\tevalue\tbitscore\n"
                "0\t1\t0.5\t50\t1.0\t1e-20\t100\n"
                "1\t0\t0.5\t50\t1.0\t1e-20\t100\n",
                encoding="utf-8",
            )
            sequence_fasta.write_text(">0|G1|a\nMMMM\n>1|G2|b\nMMMM\n", encoding="utf-8")

            summary = run_pipeline(
                NetworkOptimizationParameters(
                    input_network=initial_network,
                    proteins_tsv=proteins_tsv,
                    sequence_fasta=sequence_fasta,
                    output_dir=output_dir,
                    network_method="cutoff",
                    min_cc_size_for_representatives=5,
                )
            )

            self.assertEqual(summary["base_edge_count"], 1)
            self.assertTrue((output_dir / "base_network.tsv").exists())

    def test_pipeline_uses_completed_alignment_jobs_for_large_rbh_base_network(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            proteins_tsv = root / "proteins.tsv"
            initial_network = root / "initial.tsv"
            sequence_fasta = root / "protein_sequences.faa"
            output_dir = root / "network_optimization"
            alignments_dir = root / "alignments"
            comparison_jobs = root / "comparison_jobs.tsv"
            _write_proteins_tsv(proteins_tsv, 501)
            initial_network.write_text(
                "source_protein_index\ttarget_protein_index\tweight\tidentity\tcoverage\tevalue\tbitscore\n"
                "0\t1\t0.1\t10\t1.0\t1e-20\t100\n",
                encoding="utf-8",
            )
            sequence_fasta.write_text(">0|G0|p0\nMMMM\n>1|G1|p1\nMMMM\n", encoding="utf-8")
            _write_comparison_manifest(comparison_jobs, [(0, 1), (1, 0)])
            _write_job_hits(alignments_dir / "0__1" / "hits.tsv", [(0, 1, 0, 1, 0.9)])
            _write_job_hits(alignments_dir / "1__0" / "hits.tsv", [(1, 0, 1, 0, 0.8)])

            with patch(
                "nwnet.network_optimization.pipeline.write_base_filter_from_file",
                side_effect=AssertionError("RBH should use completed genome-pair hits when available"),
            ), patch(
                "nwnet.network_optimization.pipeline.iter_initial_network",
                side_effect=AssertionError("job-based RBH should not scan merged initial_network.tsv"),
            ):
                summary = run_pipeline(
                    NetworkOptimizationParameters(
                        input_network=initial_network,
                        proteins_tsv=proteins_tsv,
                        sequence_fasta=sequence_fasta,
                        output_dir=output_dir,
                        network_method="RBH",
                        min_cc_size_for_representatives=5,
                        alignments_dir=alignments_dir,
                        comparison_jobs_tsv=comparison_jobs,
                    )
                )

            self.assertEqual(summary["base_edge_count"], 1)
            self.assertIn("0\t1\t0.9\n", (output_dir / "base_network.tsv").read_text(encoding="utf-8"))

    def test_job_based_rbh_defaults_to_half_of_cpu_budget(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            proteins_tsv = root / "proteins.tsv"
            initial_network = root / "initial.tsv"
            sequence_fasta = root / "protein_sequences.faa"
            output_dir = root / "network_optimization"
            alignments_dir = root / "alignments"
            comparison_jobs = root / "comparison_jobs.tsv"
            observed: dict[str, int] = {}
            _write_proteins_tsv(proteins_tsv, 501)
            initial_network.write_text(
                "source_protein_index\ttarget_protein_index\tweight\tidentity\tcoverage\tevalue\tbitscore\n",
                encoding="utf-8",
            )
            sequence_fasta.write_text("", encoding="utf-8")
            _write_comparison_manifest(comparison_jobs, [(0, 1), (1, 0)])
            alignments_dir.mkdir()

            def write_empty_base_network(_manifest, _alignments_dir, output_path, *, parallel_jobs=1):
                observed["parallel_jobs"] = parallel_jobs
                output_path.write_text("source_protein_index\ttarget_protein_index\tweight\n", encoding="utf-8")
                return 0

            with patch(
                "nwnet.network_optimization.pipeline.write_rbh_filter_from_alignment_jobs",
                side_effect=write_empty_base_network,
            ):
                run_pipeline(
                    NetworkOptimizationParameters(
                        input_network=initial_network,
                        proteins_tsv=proteins_tsv,
                        sequence_fasta=sequence_fasta,
                        output_dir=output_dir,
                        threads=56,
                        network_method="RBH",
                        min_cc_size_for_representatives=5,
                        alignments_dir=alignments_dir,
                        comparison_jobs_tsv=comparison_jobs,
                    )
                )

            self.assertEqual(observed["parallel_jobs"], 28)

    def test_job_based_rbh_respects_explicit_parallel_jobs(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            proteins_tsv = root / "proteins.tsv"
            initial_network = root / "initial.tsv"
            sequence_fasta = root / "protein_sequences.faa"
            output_dir = root / "network_optimization"
            alignments_dir = root / "alignments"
            comparison_jobs = root / "comparison_jobs.tsv"
            observed: dict[str, int] = {}
            _write_proteins_tsv(proteins_tsv, 501)
            initial_network.write_text(
                "source_protein_index\ttarget_protein_index\tweight\tidentity\tcoverage\tevalue\tbitscore\n",
                encoding="utf-8",
            )
            sequence_fasta.write_text("", encoding="utf-8")
            _write_comparison_manifest(comparison_jobs, [(0, 1), (1, 0)])
            alignments_dir.mkdir()

            def write_empty_base_network(_manifest, _alignments_dir, output_path, *, parallel_jobs=1):
                observed["parallel_jobs"] = parallel_jobs
                output_path.write_text("source_protein_index\ttarget_protein_index\tweight\n", encoding="utf-8")
                return 0

            with patch(
                "nwnet.network_optimization.pipeline.write_rbh_filter_from_alignment_jobs",
                side_effect=write_empty_base_network,
            ):
                run_pipeline(
                    NetworkOptimizationParameters(
                        input_network=initial_network,
                        proteins_tsv=proteins_tsv,
                        sequence_fasta=sequence_fasta,
                        output_dir=output_dir,
                        threads=56,
                        network_method="RBH",
                        rbh_parallel_jobs=3,
                        min_cc_size_for_representatives=5,
                        alignments_dir=alignments_dir,
                        comparison_jobs_tsv=comparison_jobs,
                    )
                )

            self.assertEqual(observed["parallel_jobs"], 3)

    def test_stage_runner_preserves_auto_rbh_parallel_jobs(self) -> None:
        parameters = network_optimization_parameters_from_json(
            {
                "input_network": "initial.tsv",
                "proteins_tsv": "proteins.tsv",
                "sequence_fasta": "protein_sequences.faa",
                "output_dir": "network_optimization",
                "rbh_parallel_jobs": None,
            }
        )

        self.assertIsNone(parameters.rbh_parallel_jobs)

    def test_cc_pair_resume_requires_matching_signature_and_parameters(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            job_dir = root / "job"
            job_dir.mkdir()
            (job_dir / "hits.tsv").write_text(
                "query_protein_index\tsubject_protein_index\tquery_genome_index\tsubject_genome_index\tidentity\tcoverage\tevalue\tbitscore\tweight\n",
                encoding="utf-8",
            )
            job = CcPairJob(0, 1, 2, "left-a", "right-a")
            parameters = {
                "min_identity": 20.0,
                "min_coverage": 0.5,
                "max_evalue": 1e-5,
                "weighting": "identity",
                "align_method": "diamond",
            }

            write_done_status(job_dir, job, "diamond", parameters, 0)

            self.assertTrue(is_job_complete(job_dir, job, "diamond", parameters))
            self.assertFalse(is_job_complete(job_dir, CcPairJob(0, 1, 2, "left-b", "right-a"), "diamond", parameters))
            self.assertFalse(is_job_complete(job_dir, job, "diamond", {**parameters, "min_coverage": 0.3}))

    def test_cached_cc_fasta_requires_matching_node_signature(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "cc_1.faa"
            fasta.write_text(">1|G1|a\nMMMM\n", encoding="utf-8")
            cc_fasta_status_path(fasta).write_text(
                '{"status":"done","node_signature":"abc","protein_count":1}',
                encoding="utf-8",
            )

            self.assertTrue(is_cc_fasta_current(fasta, "abc"))
            self.assertFalse(is_cc_fasta_current(fasta, "def"))


def _proteins(genomes: list[int]) -> dict[int, ProteinInfo]:
    return {
        index: ProteinInfo(index, f"G{genome}|p{index}", genome, f"G{genome}", f"p{index}")
        for index, genome in enumerate(genomes)
    }


def _write_proteins_tsv(path: Path, genome_count: int) -> None:
    lines = ["protein_index\tprotein_id\tgenome_index\tgenome_id\tlocal_protein_id\n"]
    for index in range(genome_count):
        lines.append(f"{index}\tG{index}|p{index}\t{index}\tG{index}\tp{index}\n")
    path.write_text("".join(lines), encoding="utf-8")


def _write_comparison_manifest(path: Path, genome_pairs: list[tuple[int, int]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = ["job_id\tsource_genome_index\ttarget_genome_index\tsource_genome_id\ttarget_genome_id\tstatus\n"]
    for source, target in genome_pairs:
        lines.append(f"{source}__{target}\t{source}\t{target}\tG{source}\tG{target}\tdone\n")
    path.write_text("".join(lines), encoding="utf-8")


def _write_job_hits(path: Path, hits: list[tuple[int, int, int, int, float]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = [
        "query_protein_index\tsubject_protein_index\tquery_genome_index\tsubject_genome_index\t"
        "identity\tcoverage\tevalue\tbitscore\tweight\n"
    ]
    for query, subject, query_genome, subject_genome, weight in hits:
        lines.append(f"{query}\t{subject}\t{query_genome}\t{subject_genome}\t90\t1\t1e-20\t100\t{weight}\n")
    path.write_text("".join(lines), encoding="utf-8")


if __name__ == "__main__":
    unittest.main()
