from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

from nwnet.cli import main
from nwnet.compare import (
    ClusterSet,
    adjusted_mutual_info_score,
    adjusted_rand_score,
    fowlkes_mallows_score,
    homogeneity_completeness_v_measure,
    load_cluster_set,
    mutual_info_score,
    normalized_mutual_info_score,
    run_comparison,
    write_comparison_reports,
)
from nwnet.compare.loader import resolve_cluster_file
from nwnet.compare.metrics import (
    compute_og_matches,
    detect_merge_events,
    detect_split_events,
)


class TestCompareMetrics(unittest.TestCase):
    def test_identical_clustering(self) -> None:
        labels_a = [0, 0, 0, 1, 1, 2, 2, 2, 2]
        labels_b = [0, 0, 0, 1, 1, 2, 2, 2, 2]

        self.assertAlmostEqual(adjusted_rand_score(labels_a, labels_b), 1.0)
        self.assertAlmostEqual(adjusted_mutual_info_score(labels_a, labels_b), 1.0)
        self.assertAlmostEqual(normalized_mutual_info_score(labels_a, labels_b), 1.0)
        self.assertAlmostEqual(fowlkes_mallows_score(labels_a, labels_b), 1.0)
        h, c, v = homogeneity_completeness_v_measure(labels_a, labels_b)
        self.assertAlmostEqual(h, 1.0)
        self.assertAlmostEqual(c, 1.0)
        self.assertAlmostEqual(v, 1.0)

    def test_renamed_clusters(self) -> None:
        # Cluster IDs are arbitrary names/labels
        labels_a = ["OG1", "OG1", "OG2", "OG2", "OG3"]
        labels_b = ["CL_B", "CL_B", "CL_C", "CL_C", "CL_A"]

        self.assertAlmostEqual(adjusted_rand_score(labels_a, labels_b), 1.0)
        self.assertAlmostEqual(adjusted_mutual_info_score(labels_a, labels_b), 1.0)
        self.assertAlmostEqual(normalized_mutual_info_score(labels_a, labels_b), 1.0)
        self.assertAlmostEqual(fowlkes_mallows_score(labels_a, labels_b), 1.0)

    def test_split_cluster_properties(self) -> None:
        # labels_a has one big cluster, labels_b splits it into two
        # labels_a: [0, 0, 0, 0, 1, 1]
        # labels_b: [0, 0, 1, 1, 2, 2]
        labels_a = [0, 0, 0, 0, 1, 1]
        labels_b = [0, 0, 1, 1, 2, 2]

        h, c, v = homogeneity_completeness_v_measure(labels_a, labels_b)
        # Every cluster in b contains only elements from a single cluster in a -> homogeneity = 1.0
        self.assertAlmostEqual(h, 1.0)
        # But elements of cluster 0 in a are split across 0 and 1 in b -> completeness < 1.0
        self.assertLess(c, 1.0)
        self.assertLess(v, 1.0)

        ari = adjusted_rand_score(labels_a, labels_b)
        self.assertGreater(ari, 0.0)
        self.assertLess(ari, 1.0)

    def test_empty_and_singletons(self) -> None:
        self.assertAlmostEqual(adjusted_rand_score([], []), 1.0)
        self.assertAlmostEqual(adjusted_rand_score([1], [1]), 1.0)
        self.assertAlmostEqual(adjusted_mutual_info_score([1], [1]), 1.0)


class TestCompareLoader(unittest.TestCase):
    def setUp(self) -> None:
        self.tmp_dir = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp_dir.name)

    def tearDown(self) -> None:
        self.tmp_dir.cleanup()

    def test_load_txt_format(self) -> None:
        txt_file = self.root / "Orthogroups.txt"
        txt_file.write_text(
            "OG0000000: gene1 gene2 gene3\n"
            "OG0000001: gene4 gene5\n"
            "OG0000002: gene6\n"
        )
        cset = load_cluster_set(txt_file, name="NWNet")
        self.assertEqual(cset.cluster_count, 3)
        self.assertEqual(cset.gene_count, 6)
        self.assertEqual(cset.singletons_count, 1)
        self.assertEqual(cset.gene_to_cluster["gene1"], "OG0000000")
        self.assertEqual(cset.gene_to_cluster["gene5"], "OG0000001")

    def test_load_orthofinder_tsv(self) -> None:
        tsv_file = self.root / "Orthogroups.tsv"
        tsv_file.write_text(
            "Orthogroup\tGenomeA\tGenomeB\n"
            "OG0000000\tgene1, gene2\tgene3\n"
            "OG0000001\tgene4\tgene5\n"
        )
        cset = load_cluster_set(tsv_file, name="OrthoFinder")
        self.assertEqual(cset.cluster_count, 2)
        self.assertEqual(cset.gene_count, 5)
        self.assertEqual(cset.clusters["OG0000000"], ["gene1", "gene2", "gene3"])

    def test_load_two_column_tsv(self) -> None:
        tsv_file = self.root / "clusters.tsv"
        tsv_file.write_text(
            "Protein\tCluster\n"
            "gene1\tC1\n"
            "gene2\tC1\n"
            "gene3\tC2\n"
            "gene4\tC2\n"
        )
        cset = load_cluster_set(tsv_file, name="Custom")
        self.assertEqual(cset.cluster_count, 2)
        self.assertEqual(cset.gene_count, 4)
        self.assertEqual(cset.gene_to_cluster["gene1"], "C1")

    def test_resolve_directory(self) -> None:
        og_dir = self.root / "results" / "Orthogroups"
        og_dir.mkdir(parents=True)
        (og_dir / "Orthogroups.txt").write_text("OG001: g1 g2\n")

        resolved = resolve_cluster_file(self.root / "results")
        self.assertEqual(resolved, (og_dir / "Orthogroups.txt").resolve())


class TestCompareWorkflowAndReport(unittest.TestCase):
    def setUp(self) -> None:
        self.tmp_dir = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp_dir.name)

    def tearDown(self) -> None:
        self.tmp_dir.cleanup()

    def test_split_and_merge_detection(self) -> None:
        set_a = ClusterSet(
            name="MethodA",
            clusters={
                "OG_A1": ["g1", "g2", "g3", "g4"],  # will be split in B
                "OG_A2": ["g5", "g6"],              # will be merged in B with A3
                "OG_A3": ["g7", "g8"],
                "OG_A4": ["g9", "g10"],             # exact match
            },
        )
        set_b = ClusterSet(
            name="MethodB",
            clusters={
                "OG_B1": ["g1", "g2"],              # split half 1
                "OG_B2": ["g3", "g4"],              # split half 2
                "OG_B3": ["g5", "g6", "g7", "g8"],  # merged A2 and A3
                "OG_B4": ["g9", "g10"],             # exact match
            },
        )

        res = run_comparison(set_a, set_b)
        self.assertEqual(res.common_genes_count, 10)
        self.assertAlmostEqual(res.jaccard_a_to_b.exact_match_count, 1)  # OG_A4 == OG_B4
        self.assertEqual(len(res.split_events), 1)
        self.assertEqual(res.split_events[0].source_og, "OG_A1")
        self.assertEqual(len(res.merge_events), 1)
        self.assertEqual(res.merge_events[0].target_og, "OG_B3")

        # Test report writing
        out_dir = self.root / "report_out"
        write_comparison_reports(res, out_dir)

        self.assertTrue((out_dir / "report.md").is_file())
        self.assertTrue((out_dir / "summary.json").is_file())
        self.assertTrue((out_dir / "og_matches_a_to_b.tsv").is_file())
        self.assertTrue((out_dir / "split_events.tsv").is_file())
        self.assertTrue((out_dir / "merge_events.tsv").is_file())

        with (out_dir / "summary.json").open() as fh:
            summary_data = json.load(fh)
            self.assertEqual(summary_data["common_genes"], 10)
            self.assertIn("ari", summary_data["partition_metrics"])

    def test_cli_compare_command(self) -> None:
        file_a = self.root / "a.txt"
        file_b = self.root / "b.txt"
        out_dir = self.root / "cli_report"

        file_a.write_text("OG1: g1 g2 g3\nOG2: g4 g5\n")
        file_b.write_text("OG1: g1 g2 g3\nOG2: g4 g5\n")

        ret = main(["compare", "-a", str(file_a), "-b", str(file_b), "-o", str(out_dir), "--name-a", "A", "--name-b", "B"])
        self.assertEqual(ret, 0)
        self.assertTrue((out_dir / "report.md").is_file())


if __name__ == "__main__":
    unittest.main()
