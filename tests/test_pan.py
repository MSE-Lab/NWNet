from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

from nwnet.cli import main
from nwnet.pan import (
    PanGenomeData,
    bootstrap_saturation_estimate,
    compute_mds,
    compute_pan_stats,
    compute_pca,
    compute_rarefaction_curve,
    fit_core_genome_decay,
    fit_heaps_law,
    load_pan_input,
    run_pan_analysis,
    write_pan_reports,
)
from nwnet.compare.loader import ClusterSet


def _make_data(clusters: dict[str, list[str]]) -> PanGenomeData:
    cluster_set = ClusterSet(name="Test", clusters=clusters)
    gene_to_genome: dict[str, str] = {}
    for genes in clusters.values():
        for gene in genes:
            gene_to_genome[gene] = gene.split("_", 1)[0]
    genomes = sorted(set(gene_to_genome.values()))
    return PanGenomeData(cluster_set=cluster_set, gene_to_genome=gene_to_genome, genomes=genomes)


class TestPanStats(unittest.TestCase):
    def test_classification_thresholds(self) -> None:
        # 4 genomes: G1..G4
        clusters = {
            "OG_core": ["G1_g1", "G2_g1", "G3_g1", "G4_g1"],       # 4/4 = 100% -> Core
            "OG_shell": ["G1_g2", "G2_g2"],                        # 2/4 = 50% -> Shell
            "OG_cloud": ["G1_g3"],                                 # 1/4 = 25% -> still Shell (>=15%)
            "OG_cloud2": ["G1_g4"],                                # will also be 25%; test separate low case below
        }
        data = _make_data(clusters)
        stats = compute_pan_stats(data, core_threshold=0.99, softcore_threshold=0.95, shell_threshold=0.15)
        self.assertIn("OG_core", stats.classification.core)
        self.assertIn("OG_shell", stats.classification.shell)
        self.assertEqual(stats.total_clusters, 4)
        self.assertEqual(len(stats.genomes), 4)

    def test_cloud_classification_below_shell_threshold(self) -> None:
        # 20 genomes, one OG present in only 1 genome -> 5% < 15% shell threshold -> Cloud
        clusters = {"OG_cloud": ["G1_g1"]}
        for i in range(2, 21):
            clusters[f"OG_dummy_{i}"] = [f"G{i}_g1"]
        data = _make_data(clusters)
        stats = compute_pan_stats(data)
        self.assertIn("OG_cloud", stats.classification.cloud)

    def test_single_copy_core_detection(self) -> None:
        clusters = {
            "OG_sc": ["G1_g1", "G2_g1"],       # single copy in both genomes -> single copy core
            "OG_multi": ["G1_g2", "G1_g3", "G2_g2"],  # G1 has 2 copies -> not single copy
        }
        data = _make_data(clusters)
        stats = compute_pan_stats(data, core_threshold=1.0, softcore_threshold=0.99, shell_threshold=0.1)
        self.assertIn("OG_sc", stats.single_copy_core)
        self.assertNotIn("OG_multi", stats.single_copy_core)

    def test_private_genes_per_genome(self) -> None:
        clusters = {
            "OG_shared": ["G1_g1", "G2_g1"],
            "OG_private_g1": ["G1_g2", "G1_g3"],  # only in G1 -> private
        }
        data = _make_data(clusters)
        stats = compute_pan_stats(data)
        g1_stats = next(g for g in stats.genome_stats if g.genome == "G1")
        self.assertEqual(g1_stats.private_genes, 2)
        self.assertEqual(g1_stats.private_orthogroups, 1)

    def test_size_distribution(self) -> None:
        clusters = {
            "OG1": ["G1_g1"],
            "OG2": ["G1_g2", "G2_g1", "G3_g1"],
        }
        data = _make_data(clusters)
        stats = compute_pan_stats(data)
        self.assertEqual(stats.singleton_count, 1)
        self.assertEqual(stats.size_distribution["1 (singleton)"], 1)
        self.assertEqual(stats.size_distribution["2-5"], 1)


class TestPanCurve(unittest.TestCase):
    def test_rarefaction_curve_monotonic_pan(self) -> None:
        clusters = {
            "OG1": ["G1_g1", "G2_g1", "G3_g1"],
            "OG2": ["G1_g2"],
            "OG3": ["G2_g2"],
            "OG4": ["G3_g2"],
        }
        data = _make_data(clusters)
        curve = compute_rarefaction_curve(data, permutations=10, seed=1)
        # Pan curve should be non-decreasing as more genomes are added
        for i in range(1, len(curve.pan_mean)):
            self.assertGreaterEqual(curve.pan_mean[i], curve.pan_mean[i - 1])
        # With 3 genomes, at N=3 all 4 OGs should be discovered
        self.assertAlmostEqual(curve.pan_mean[-1], 4.0)

    def test_heaps_fit_returns_reasonable_values(self) -> None:
        clusters = {}
        # Build a scenario across 6 genomes with growing pan-genome (open-like)
        for i in range(1, 7):
            clusters[f"OG_core_{i}"] = [f"G{g}_core{i}" for g in range(1, 7)]
        for i in range(1, 7):
            clusters[f"OG_unique_{i}"] = [f"G{i}_uniq{i}"]
        data = _make_data(clusters)
        curve = compute_rarefaction_curve(data, permutations=20, seed=2)
        heaps = fit_heaps_law(curve)
        self.assertIsNotNone(heaps)
        self.assertGreaterEqual(heaps.r_squared, -1.0)  # sanity, fit exists
        self.assertGreater(heaps.kappa, 0)

    def test_core_genome_decay_fit_estimates_asymptote(self) -> None:
        # Core genome shrinks from 3 genes (N=1) towards 1 shared gene as more genomes are added.
        clusters = {
            "OG_core": [f"G{g}_core" for g in range(1, 7)],
            "OG_unique_1": ["G1_uniq1"],
            "OG_unique_2": ["G2_uniq2"],
            "OG_unique_3": ["G3_uniq3"],
            "OG_unique_4": ["G4_uniq4"],
            "OG_unique_5": ["G5_uniq5"],
            "OG_unique_6": ["G6_uniq6"],
        }
        data = _make_data(clusters)
        curve = compute_rarefaction_curve(data, permutations=20, seed=3)
        core_fit = fit_core_genome_decay(curve)
        self.assertIsNotNone(core_fit)
        # Only OG_core is shared by all genomes, so the asymptotic core size should be close to 1.
        self.assertAlmostEqual(core_fit.core_inf, 1.0, delta=0.5)
        self.assertGreaterEqual(core_fit.r_squared, 0.0)

    def test_curve_stores_trajectories_for_bootstrap(self) -> None:
        clusters = {
            "OG1": ["G1_g1", "G2_g1", "G3_g1"],
            "OG2": ["G1_g2"],
        }
        data = _make_data(clusters)
        curve = compute_rarefaction_curve(data, permutations=15, seed=4)
        self.assertEqual(len(curve.pan_trajectories), 15)
        self.assertEqual(len(curve.core_trajectories), 15)
        for trajectory in curve.pan_trajectories:
            self.assertEqual(len(trajectory), len(curve.genome_counts))

    def test_bootstrap_saturation_estimate_returns_confidence_intervals(self) -> None:
        clusters = {}
        for i in range(1, 7):
            clusters[f"OG_core_{i}"] = [f"G{g}_core{i}" for g in range(1, 7)]
        for i in range(1, 7):
            clusters[f"OG_unique_{i}"] = [f"G{i}_uniq{i}"]
        data = _make_data(clusters)
        curve = compute_rarefaction_curve(data, permutations=20, seed=5)
        sat = bootstrap_saturation_estimate(curve, n_bootstrap=30, extrapolation_factor=2.0, seed=6)
        self.assertIsNotNone(sat)
        self.assertEqual(sat.n_bootstrap, 30)
        self.assertEqual(sat.extrapolated_n, 12)
        self.assertLessEqual(sat.gamma_ci[0], sat.gamma_mean)
        self.assertGreaterEqual(sat.gamma_ci[1], sat.gamma_mean)
        self.assertLessEqual(sat.pan_size_ci[0], sat.pan_size_ci[1])


class TestPanOrdination(unittest.TestCase):
    def test_pca_basic_shape_and_variance(self) -> None:
        clusters = {
            "OG_core": ["G1_g1", "G2_g1", "G3_g1", "G4_g1"],
            "OG_1_2": ["G1_g2", "G2_g2"],
            "OG_3_4": ["G3_g2", "G4_g2"],
            "OG_private_g1": ["G1_g3"],
        }
        data = _make_data(clusters)
        stats = compute_pan_stats(data)
        result = compute_pca(stats, n_components=2)
        self.assertIsNotNone(result)
        self.assertEqual(result.method, "PCA")
        self.assertEqual(len(result.genomes), 4)
        self.assertEqual(len(result.coordinates), 4)
        for coord in result.coordinates:
            self.assertEqual(len(coord), 2)
        self.assertEqual(len(result.explained_variance_ratio), 2)
        for ratio in result.explained_variance_ratio:
            self.assertGreaterEqual(ratio, 0.0)
            self.assertLessEqual(ratio, 1.0)

    def test_mds_basic_shape_and_grouping(self) -> None:
        # G1/G2 share everything; G3/G4 share everything; G1/G2 vs G3/G4 share nothing extra.
        clusters = {
            "OG_12": ["G1_g1", "G2_g1"],
            "OG_12b": ["G1_g2", "G2_g2"],
            "OG_34": ["G3_g1", "G4_g1"],
            "OG_34b": ["G3_g2", "G4_g2"],
        }
        data = _make_data(clusters)
        stats = compute_pan_stats(data)
        result = compute_mds(stats, n_components=2, metric="jaccard")
        self.assertIsNotNone(result)
        self.assertEqual(result.method, "MDS")
        self.assertEqual(result.distance_metric, "jaccard")
        self.assertEqual(len(result.genomes), 4)
        coords_by_genome = dict(zip(result.genomes, result.coordinates))
        # G1 and G2 are identical in gene content -> identical MDS coordinates.
        self.assertAlmostEqual(coords_by_genome["G1"][0], coords_by_genome["G2"][0], places=6)
        self.assertAlmostEqual(coords_by_genome["G3"][0], coords_by_genome["G4"][0], places=6)
        # The two groups should be separated along the first axis.
        self.assertNotAlmostEqual(coords_by_genome["G1"][0], coords_by_genome["G3"][0], places=3)

    def test_mds_hamming_metric_option(self) -> None:
        clusters = {
            "OG1": ["G1_g1", "G2_g1"],
            "OG2": ["G1_g2"],
        }
        data = _make_data(clusters)
        stats = compute_pan_stats(data)
        result = compute_mds(stats, n_components=1, metric="hamming")
        self.assertIsNotNone(result)
        self.assertEqual(result.distance_metric, "hamming")
        self.assertEqual(result.n_components, 1)

    def test_run_pan_analysis_includes_ordination(self) -> None:
        clusters = {
            "OG1": ["G1_g1", "G2_g1", "G3_g1"],
            "OG2": ["G1_g2"],
            "OG3": ["G2_g2"],
        }
        data = _make_data(clusters)
        res = run_pan_analysis(data, curve_permutations=5)
        self.assertIsNotNone(res.pca)
        self.assertIsNotNone(res.mds)
        res_disabled = run_pan_analysis(data, curve_permutations=5, run_pca=False, run_mds=False)
        self.assertIsNone(res_disabled.pca)
        self.assertIsNone(res_disabled.mds)


class TestPanLoader(unittest.TestCase):
    def setUp(self) -> None:
        self.tmp_dir = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp_dir.name)

    def tearDown(self) -> None:
        self.tmp_dir.cleanup()

    def test_infer_genome_from_pipe_delimiter(self) -> None:
        txt_file = self.root / "Orthogroups.txt"
        txt_file.write_text(
            "OG0000000: GENOME1|gene1 GENOME2|gene2\n"
            "OG0000001: GENOME1|gene3\n"
        )
        data = load_pan_input(txt_file, name="Test")
        self.assertIn("GENOME1", data.genomes)
        self.assertIn("GENOME2", data.genomes)
        self.assertEqual(data.gene_to_genome["GENOME1|gene1"], "GENOME1")

    def test_infer_genome_from_nwnet_qualified_ids(self) -> None:
        # `nwnet run` writes '<genome_id>|<local_id>', so the '|' prefix is the
        # genome name even though the local IDs also contain '_'.
        txt_file = self.root / "Orthogroups.txt"
        txt_file.write_text(
            "OG0000000: A|A_1 B|B_1 C|C_1\n"
            "OG0000001: A|A_2 B|B_2\n"
        )
        data = load_pan_input(txt_file, name="Test")
        self.assertEqual(data.genomes, ["A", "B", "C"])
        self.assertEqual(data.gene_to_genome["A|A_1"], "A")

    def test_infer_genome_from_orthofinder_tsv_columns(self) -> None:
        tsv_file = self.root / "Orthogroups.tsv"
        tsv_file.write_text(
            "Orthogroup\tGenomeA\tGenomeB\n"
            "OG0000000\tgene1, gene2\tgene3\n"
        )
        data = load_pan_input(tsv_file, name="Test")
        self.assertEqual(data.gene_to_genome["gene1"], "GenomeA")
        self.assertEqual(data.gene_to_genome["gene3"], "GenomeB")

    def test_explicit_genome_map_overrides_inference(self) -> None:
        txt_file = self.root / "Orthogroups.txt"
        txt_file.write_text("OG0000000: geneA geneB\n")
        map_file = self.root / "genome_map.tsv"
        map_file.write_text("geneA\tMyGenome1\ngeneB\tMyGenome2\n")
        data = load_pan_input(txt_file, name="Test", genome_map_path=map_file)
        self.assertEqual(data.gene_to_genome["geneA"], "MyGenome1")
        self.assertEqual(data.gene_to_genome["geneB"], "MyGenome2")

    def test_genome_map_missing_gene_raises(self) -> None:
        txt_file = self.root / "Orthogroups.txt"
        txt_file.write_text("OG0000000: geneA geneB\n")
        map_file = self.root / "genome_map.tsv"
        map_file.write_text("geneA\tMyGenome1\n")
        with self.assertRaises(ValueError):
            load_pan_input(txt_file, name="Test", genome_map_path=map_file)


class TestPanReportAndCli(unittest.TestCase):
    def setUp(self) -> None:
        self.tmp_dir = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp_dir.name)

    def tearDown(self) -> None:
        self.tmp_dir.cleanup()

    def test_write_pan_reports_no_plots(self) -> None:
        clusters = {
            "OG1": ["G1_g1", "G2_g1", "G3_g1"],
            "OG2": ["G1_g2"],
        }
        data = _make_data(clusters)
        res = run_pan_analysis(data, curve_permutations=5)
        out_dir = self.root / "pan_out"
        write_pan_reports(res, out_dir, plots="none")

        self.assertTrue((out_dir / "report.md").is_file())
        self.assertTrue((out_dir / "summary.json").is_file())
        self.assertTrue((out_dir / "gene_presence_absence.csv").is_file())
        self.assertTrue((out_dir / "private_genes_per_genome.tsv").is_file())
        self.assertFalse((out_dir / "plots").exists())

        with (out_dir / "summary.json").open() as fh:
            summary = json.load(fh)
            self.assertIn("category_counts", summary)
            self.assertEqual(summary["total_clusters"], 2)

    def test_write_pan_reports_with_selected_plots(self) -> None:
        clusters = {
            "OG1": ["G1_g1", "G2_g1", "G3_g1"],
            "OG2": ["G1_g2"],
            "OG3": ["G2_g2"],
        }
        data = _make_data(clusters)
        res = run_pan_analysis(data, curve_permutations=5)
        out_dir = self.root / "pan_out_plots"
        write_pan_reports(res, out_dir, plots="pie,freq")

        self.assertTrue((out_dir / "plots" / "pan_categories.png").is_file())
        self.assertTrue((out_dir / "plots" / "og_size_distribution.png").is_file())
        self.assertFalse((out_dir / "plots" / "rarefaction_curve.png").exists())

    def test_write_pan_reports_pca_mds_outputs(self) -> None:
        clusters = {
            "OG1": ["G1_g1", "G2_g1", "G3_g1"],
            "OG2": ["G1_g2"],
            "OG3": ["G2_g2"],
            "OG4": ["G3_g2"],
        }
        data = _make_data(clusters)
        res = run_pan_analysis(data, curve_permutations=5)
        out_dir = self.root / "pan_out_ordination"
        write_pan_reports(res, out_dir, plots="pca,mds")

        self.assertTrue((out_dir / "plots" / "pca_scatter.png").is_file())
        self.assertTrue((out_dir / "plots" / "mds_scatter.png").is_file())
        with (out_dir / "summary.json").open() as fh:
            summary = json.load(fh)
            self.assertIn("pca", summary)
            self.assertIn("mds", summary)
            self.assertIsNotNone(summary["pca"])
            self.assertIsNotNone(summary["mds"])

    def test_cli_pan_command(self) -> None:
        input_file = self.root / "Orthogroups.txt"
        input_file.write_text(
            "OG0000000: G1|gene1 G2|gene2 G3|gene3\n"
            "OG0000001: G1|gene4\n"
        )
        out_dir = self.root / "cli_pan_report"

        ret = main([
            "pan", "-i", str(input_file), "-o", str(out_dir),
            "--curve-permutations", "5", "--plots", "none",
        ])
        self.assertEqual(ret, 0)
        self.assertTrue((out_dir / "report.md").is_file())
        self.assertTrue((out_dir / "summary.json").is_file())


if __name__ == "__main__":
    unittest.main()
