from __future__ import annotations

import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from nwnet.cli import build_parser
from nwnet.alignment import DEFAULT_MAX_TARGET_SEQS, SearchBackend, get_backend
from nwnet.alignment.base import subject_signature
from nwnet.alignment.diamond import _is_invalid_database_error
from nwnet.core.io_utils import ensure_dir
from nwnet.alignment.hits import HitFormatError, compute_coverage, compute_weight, iter_hits, parse_backend_hits
from nwnet.initial_network.fasta import build_records, discover_fasta_files
from nwnet.initial_network import InitialNetworkParameters, run_pipeline
from nwnet.initial_network.jobs import ComparisonJob, is_job_complete
from nwnet.initial_network.pipeline import make_alignment_parameters, prepare_subject_databases
from nwnet.parameters import (
    PipelineParameters,
    initial_parameters,
    network_optimization_parameters,
    orthogroup_parameters,
    pipeline_parameters_from_args,
)
from nwnet.pipeline import ExistingResultsError, run_pipeline as run_full_pipeline
from nwnet.preflight import check_preflight
from nwnet.core.scheduler import choose_thread_layout
from nwnet.initial_network.small_world import build_newman_watts_strogatz, normalize_k


class FakeBackend(SearchBackend):
    name = "diamond"

    def __init__(self) -> None:
        self.search_calls = 0

    def check_available(self) -> None:
        return None

    def search(self, query_fasta: Path, subject_fasta: Path, work_dir: Path, threads: int, evalue: float) -> Path:
        self.search_calls += 1
        raw_hits = work_dir / "raw_hits.tsv"
        query_id = _first_id(query_fasta)
        subject_id = _first_id(subject_fasta)
        raw_hits.write_text(
            f"{query_id}\t{subject_id}\t45.0\t10\t10\t10\t1e-20\t80\n",
            encoding="utf-8",
        )
        return raw_hits


class Stage1Tests(unittest.TestCase):
    def test_build_records_uses_full_protein_id(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "g1.faa").write_text(
                ">GCA_1|ORF_00008 desc\nMKT\n>GCA_1|ORF_00009\nAAA\n",
                encoding="utf-8",
            )
            (root / "g2.faa").write_text(">GCA_2|ORF_00008 desc\nMKT\n", encoding="utf-8")

            genomes, proteins = build_records(discover_fasta_files(root))

            self.assertEqual([genome.genome_id for genome in genomes], ["GCA_1", "GCA_2"])
            self.assertEqual(proteins[0].protein_id, "GCA_1|ORF_00008")
            self.assertEqual(proteins[2].protein_id, "GCA_2|ORF_00008")
            self.assertEqual(proteins[2].local_protein_id, "ORF_00008")

    def test_build_records_accepts_uniprot_headers_with_file_genome_id(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "UP000000425_122586.fasta").write_text(
                ">sp|P14835|PSBH_SYNY3 Photosystem II reaction center protein H\n"
                "MAQRTR\n"
                ">tr|A0A000|EXAMPLE Unreviewed protein\n"
                "MNNNNN\n",
                encoding="utf-8",
            )
            (root / "UP000000001_000001.fasta").write_text(
                ">sp|Q00001|PSBH_OTHER Different accession in another genome\n"
                "MAQRTR\n",
                encoding="utf-8",
            )

            genomes, proteins = build_records(discover_fasta_files(root))

            self.assertEqual(genomes[1].genome_id, "UP000000425_122586")
            self.assertEqual(proteins[1].protein_id, "P14835")
            self.assertEqual(proteins[2].protein_id, "A0A000")
            self.assertEqual(proteins[1].local_protein_id, "P14835")

    def test_user_odd_k_is_adjusted_and_warned(self) -> None:
        k, warnings = normalize_k(n=12, k=3, user_supplied=True)
        self.assertEqual(k, 4)
        self.assertIn("adjusted", warnings[0])

    def test_small_world_metrics_are_reported(self) -> None:
        result = build_newman_watts_strogatz(n=8, k=2, p=0.2, seed=1, user_supplied_k=True)
        self.assertIn("is_connected", result.metrics)
        self.assertIn("average_clustering", result.metrics)
        self.assertIn("average_shortest_path_length", result.metrics)
        self.assertGreater(len(result.edges), 0)

    def test_small_world_matches_networkx_compatible_reference_metrics(self) -> None:
        result = build_newman_watts_strogatz(n=45, k=12, p=0.2, seed=42, user_supplied_k=True)

        self.assertEqual(len(result.edges), 327)
        self.assertAlmostEqual(result.metrics["average_shortest_path_length"], 1.7242424242424241)
        self.assertAlmostEqual(result.metrics["average_clustering"], 0.5514397449433569)

    def test_thread_layout_prefers_four_threads_when_it_uses_same_total_cpu(self) -> None:
        layout = choose_thread_layout(total_threads=100, unfinished_job_count=100)
        self.assertEqual(layout.parallel_jobs, 25)
        self.assertEqual(layout.threads_per_job, 4)
        self.assertEqual(layout.used_threads, 100)

    def test_hit_filter_and_weighting(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            raw = root / "raw.tsv"
            raw.write_text(
                "G1|a\tG2|b\t19.0\t10\t10\t10\t1e-20\t80\n"
                "G1|a\tG2|b\t45.0\t5\t20\t20\t1e-20\t80\n"
                "G1|a\tG2|b\t45.0\t10\t10\t10\t1e-20\t80\n",
                encoding="utf-8",
            )
            _, proteins = build_records(
                [
                    _write_fasta(root / "g1.faa", ">G1|a\nMMMMMMMMMM\n"),
                    _write_fasta(root / "g2.faa", ">G2|b\nMMMMMMMMMM\n"),
                ]
            )
            lookup = {protein.protein_id: protein for protein in proteins}

            hits = parse_backend_hits(raw, lookup, 20.0, 0.5, 1e-5, "identity")

            self.assertEqual(len(hits), 1)
            self.assertEqual(hits[0].weight, 0.45)
            self.assertEqual(compute_coverage(5, 20, 10), 0.25)
            self.assertAlmostEqual(compute_weight(50, 100, 1e-20, "evalue"), 20.0)

    def test_initial_network_pipeline_with_resume(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            input_dir = root / "input"
            output_dir = root / "output"
            input_dir.mkdir()
            _write_fasta(input_dir / "g1.faa", ">G1|a\nMMMMMMMMMM\n")
            _write_fasta(input_dir / "g2.faa", ">G2|b\nMMMMMMMMMM\n")
            fake_backend = FakeBackend()

            with patch("nwnet.initial_network.pipeline.get_backend", return_value=fake_backend):
                summary = run_pipeline(
                    InitialNetworkParameters(input_dir=input_dir, output_dir=output_dir, threads=4, k=1, weighting="identity")
                )
                resumed = run_pipeline(
                    InitialNetworkParameters(input_dir=input_dir, output_dir=output_dir, threads=4, k=1, weighting="identity")
                )
                changed_parameters = run_pipeline(
                    InitialNetworkParameters(input_dir=input_dir, output_dir=output_dir, threads=4, k=1, weighting="identity", min_coverage=0.3)
                )

            self.assertEqual(summary["initial_edge_count"], 2)
            self.assertEqual(resumed["pending_job_count"], 0)
            self.assertEqual(changed_parameters["pending_job_count"], 2)
            self.assertEqual(fake_backend.search_calls, 4)
            self.assertTrue(is_job_complete(output_dir / "alignments" / "0__1"))
            self.assertTrue(is_job_complete(output_dir / "alignments" / "1__0"))
            network = output_dir / "initial_network" / "initial_protein_network.tsv"
            self.assertIn("source_protein_index", network.read_text(encoding="utf-8"))
            self.assertIn("0\t1\t0.45", network.read_text(encoding="utf-8"))
            normalized_fasta = output_dir / "mappings" / "genome_fastas" / "0.faa"
            self.assertIn(">G1|a", normalized_fasta.read_text(encoding="utf-8"))

    def test_initial_network_pipeline_streams_completed_hits_without_merge_list(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            input_dir = root / "input"
            output_dir = root / "output"
            input_dir.mkdir()
            _write_fasta(input_dir / "g1.faa", ">G1|a\nMMMMMMMMMM\n")
            _write_fasta(input_dir / "g2.faa", ">G2|b\nMMMMMMMMMM\n")
            fake_backend = FakeBackend()

            with patch("nwnet.initial_network.pipeline.get_backend", return_value=fake_backend):
                summary = run_pipeline(
                    InitialNetworkParameters(input_dir=input_dir, output_dir=output_dir, threads=4, k=1, weighting="identity")
                )

            self.assertEqual(summary["initial_edge_count"], 2)
            network = output_dir / "initial_network" / "initial_protein_network.tsv"
            self.assertIn("0\t1\t0.45", network.read_text(encoding="utf-8"))

    def test_cli_run_uses_align_method_parameter(self) -> None:
        parser = build_parser()
        args = parser.parse_args(
            [
                "run",
                "--input-dir",
                "input",
                "--output-dir",
                "output",
                "--align-method",
                "blastp",
            ]
        )
        parameters = pipeline_parameters_from_args(args)
        self.assertEqual(parameters.align_method, "blastp")

    def test_cli_run_normalizes_gbr_network_method(self) -> None:
        parser = build_parser()
        args = parser.parse_args(
            [
                "run",
                "--input-dir",
                "input",
                "--output-dir",
                "output",
                "--network-method",
                "gbr",
            ]
        )
        parameters = pipeline_parameters_from_args(args)
        self.assertEqual(parameters.network_method, "GBR")

    def test_cli_run_accepts_rbh_parallel_jobs(self) -> None:
        parser = build_parser()
        args = parser.parse_args(
            [
                "run",
                "--input-dir",
                "input",
                "--output-dir",
                "output",
                "--rbh-parallel-jobs",
                "3",
            ]
        )
        parameters = pipeline_parameters_from_args(args)
        self.assertEqual(parameters.rbh_parallel_jobs, 3)

    def test_cli_run_defaults_rbh_parallel_jobs_to_auto(self) -> None:
        parser = build_parser()
        args = parser.parse_args(
            [
                "run",
                "--input-dir",
                "input",
                "--output-dir",
                "output",
            ]
        )
        parameters = pipeline_parameters_from_args(args)
        self.assertIsNone(parameters.rbh_parallel_jobs)

    def test_iter_hits_returns_nothing_for_an_empty_file(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "hits.tsv"
            path.write_text("", encoding="utf-8")
            self.assertEqual(list(iter_hits(path)), [])

    def test_iter_hits_rejects_a_truncated_row(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "hits.tsv"
            path.write_text(
                "query_protein_index\tsubject_protein_index\tquery_genome_index\tsubject_genome_index\t"
                "identity\tcoverage\tevalue\tbitscore\tweight\n"
                "0\t1\t0\t1\t50\t1.0\t1e-20\t100\t0.5\n"
                "0\t2\t0\t1\t50\n",
                encoding="utf-8",
            )
            with self.assertRaises(HitFormatError) as caught:
                list(iter_hits(path))
            self.assertIn("truncated", str(caught.exception))

    def test_backend_capability_flags(self) -> None:
        self.assertTrue(get_backend("diamond").supports_prebuilt_databases)
        blastp = get_backend("blastp")
        self.assertFalse(blastp.supports_prebuilt_databases)
        for call in (
            lambda: blastp.make_database(Path("s.faa"), Path("db")),
            lambda: blastp.database_path(Path("db")),
            lambda: blastp.search_database(Path("q.faa"), Path("db"), Path("h.tsv"), 1, 1e-5),
            lambda: blastp.search_prebuilt(Path("q.faa"), Path("s.faa"), Path("db"), Path("h.tsv"), 1, 1e-5),
        ):
            with self.assertRaises(NotImplementedError):
                call()

    def test_get_backend_rejects_the_removed_mmseqs_backend(self) -> None:
        for name in ("mmseqs", "mmseqs2"):
            with self.subTest(name=name), self.assertRaises(ValueError):
                get_backend(name)

    def test_prepare_subject_databases_dispatches_on_capability(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            input_dir = root / "input"
            input_dir.mkdir()
            _write_fasta(input_dir / "g1.faa", ">G1|a\nMMMMMMMMMM\n")
            _write_fasta(input_dir / "g2.faa", ">G2|b\nMMMMMMMMMM\n")
            genomes, _ = build_records(discover_fasta_files(input_dir))
            jobs = [ComparisonJob(source=genomes[0], target=genomes[1])]
            parameters = InitialNetworkParameters(input_dir=input_dir, output_dir=root / "out")

            self.assertEqual(prepare_subject_databases(parameters, FakeBackend(), jobs), {})

            class CapableFakeBackend(FakeBackend):
                name = "fakedb"
                supports_prebuilt_databases = True

                def __init__(self) -> None:
                    super().__init__()
                    self.built: list[Path] = []

                def database_path(self, db_prefix: Path) -> Path:
                    return db_prefix.with_suffix(".fakedb")

                def make_database(self, subject_fasta: Path, db_prefix: Path) -> None:
                    self.built.append(db_prefix)
                    ensure_dir(db_prefix.parent)
                    self.database_path(db_prefix).write_text("", encoding="utf-8")

            backend = CapableFakeBackend()
            cache = prepare_subject_databases(parameters, backend, jobs)
            self.assertEqual(list(cache), [genomes[1].genome_index])
            self.assertEqual(backend.built, list(cache.values()))
            self.assertEqual(cache[genomes[1].genome_index].parent.name, "fakedb")

            prepare_subject_databases(parameters, backend, jobs)
            self.assertEqual(len(backend.built), 1)

            _write_fasta(genomes[1].fasta_path, ">G2|b\nMMMMMMMMMK\n")
            prepare_subject_databases(parameters, backend, jobs)
            self.assertEqual(len(backend.built), 2)

    def test_search_prebuilt_rebuilds_a_corrupt_database_once(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            subject = root / "s.faa"
            _write_fasta(subject, ">G1|a\nMMMMMMMMMM\n")
            backend = get_backend("diamond")
            db_prefix = root / "db"
            raw_hits = root / "raw_hits.tsv"
            builds: list[Path] = []
            attempts: list[Path] = []

            def fake_make_database(subject_fasta: Path, prefix: Path) -> None:
                builds.append(prefix)
                backend.database_path(prefix).write_text("db", encoding="utf-8")

            def fake_search_database(query, prefix, hits, threads, evalue):
                attempts.append(prefix)
                if len(attempts) == 1:
                    raise RuntimeError("Error: Database file is not a DIAMOND database.")
                hits.write_text("", encoding="utf-8")
                return hits

            with (
                patch.object(backend, "make_database", side_effect=fake_make_database),
                patch.object(backend, "search_database", side_effect=fake_search_database),
            ):
                self.assertEqual(
                    backend.search_prebuilt(subject, subject, db_prefix, raw_hits, 1, 1e-5),
                    raw_hits,
                )
            self.assertEqual(len(builds), 2)
            self.assertEqual(len(attempts), 2)
            self.assertTrue(backend.is_database_current(db_prefix, subject_signature(subject)))

    def test_invalid_database_error_detection(self) -> None:
        for message, expected in (
            ("Error: Database file is not a DIAMOND database.", True),
            ("Opening the database... Error opening file /tmp/db", True),
            ("Error: Invalid e-value", False),
        ):
            with self.subTest(message=message):
                self.assertEqual(_is_invalid_database_error(message), expected)

    def test_cli_run_defaults_max_target_seqs(self) -> None:
        parser = build_parser()
        args = parser.parse_args(["run", "--input-dir", "input", "--output-dir", "output"])
        parameters = pipeline_parameters_from_args(args)
        self.assertEqual(parameters.max_target_seqs, DEFAULT_MAX_TARGET_SEQS)
        self.assertEqual(initial_parameters(parameters).max_target_seqs, DEFAULT_MAX_TARGET_SEQS)

    def test_cli_run_passes_max_target_seqs_to_all_stages(self) -> None:
        parser = build_parser()
        args = parser.parse_args(
            ["run", "--input-dir", "input", "--output-dir", "output", "--max-target-seqs", "1200"]
        )
        parameters = pipeline_parameters_from_args(args)
        self.assertEqual(parameters.max_target_seqs, 1200)
        self.assertEqual(initial_parameters(parameters).max_target_seqs, 1200)
        self.assertEqual(network_optimization_parameters(parameters).max_target_seqs, 1200)
        self.assertEqual(orthogroup_parameters(parameters).max_target_seqs, 1200)

    def test_backends_use_configured_max_target_seqs(self) -> None:
        backend = get_backend("diamond", "fast", 1200)
        with patch("nwnet.alignment.diamond.run_command") as mocked_run:
            backend.search_database(Path("q.faa"), Path("db"), Path("hits.tsv"), 1, 1e-5)
        command = mocked_run.call_args.args[0]
        self.assertEqual(command[command.index("--max-target-seqs") + 1], "1200")

        blastp = get_backend("blastp", max_target_seqs=7)
        self.assertEqual(blastp.max_target_seqs, 7)
        with self.assertRaises(ValueError):
            get_backend("diamond", max_target_seqs=0)

    def test_max_target_seqs_is_part_of_job_signature(self) -> None:
        parser = build_parser()
        base = ["run", "--input-dir", "input", "--output-dir", "output"]
        default_parameters = initial_parameters(pipeline_parameters_from_args(parser.parse_args(base)))
        raised_parameters = initial_parameters(
            pipeline_parameters_from_args(parser.parse_args(base + ["--max-target-seqs", "1200"]))
        )
        self.assertNotEqual(
            make_alignment_parameters(default_parameters),
            make_alignment_parameters(raised_parameters),
        )

    def test_cli_run_accepts_min_representatives(self) -> None:
        parser = build_parser()
        args = parser.parse_args(
            [
                "run",
                "--input-dir",
                "input",
                "--output-dir",
                "output",
                "--min-representatives",
                "3",
            ]
        )
        parameters = pipeline_parameters_from_args(args)
        self.assertEqual(parameters.min_representatives, 3)
        self.assertEqual(network_optimization_parameters(parameters).min_representatives, 3)

    def test_cli_run_defaults_min_representatives_to_one(self) -> None:
        parser = build_parser()
        args = parser.parse_args(["run", "--input-dir", "input", "--output-dir", "output"])
        parameters = pipeline_parameters_from_args(args)
        self.assertEqual(parameters.min_representatives, 1)

    def test_cli_run_rejects_invalid_representative_bounds(self) -> None:
        parser = build_parser()
        base = ["run", "--input-dir", "input", "--output-dir", "output"]
        with self.assertRaises(ValueError):
            pipeline_parameters_from_args(parser.parse_args(base + ["--min-representatives", "0"]))
        with self.assertRaises(ValueError):
            pipeline_parameters_from_args(
                parser.parse_args(base + ["--min-representatives", "4", "--max-representatives", "3"])
            )

    def test_cli_run_no_longer_accepts_keep_intermediates(self) -> None:
        parser = build_parser()
        with self.assertRaises(SystemExit):
            parser.parse_args(
                ["run", "--input-dir", "input", "--output-dir", "output", "--keep-intermediates"]
            )

    def test_cli_run_rejects_out_of_range_values(self) -> None:
        parser = build_parser()
        base = ["run", "--input-dir", "input", "--output-dir", "output"]
        invalid_options = [
            ["--threads", "0"],
            ["--k", "0"],
            ["--rbh-parallel-jobs", "0"],
            ["--min-cc-size-for-representatives", "0"],
            ["--min-cc-size-for-adaptive-mcl", "0"],
            ["--max-meta-component-protein-count", "0"],
            ["--skip-largest-meta-components", "-1"],
            ["--min-weight", "-0.1"],
            ["--cross-cc-weight-discount", "0"],
            ["--cross-cc-weight-discount", "1.5"],
            ["--modularity-threshold", "1.5"],
            ["--copy-number-threshold", "1.0"],
            ["--genome-coverage-threshold", "5"],
            ["--single-copy-threshold", "-0.1"],
            ["--post-mcl-min-connectivity", "1.5"],
            ["--post-mcl-min-genome-jaccard", "2"],
            ["--softcore-coverage-threshold", "1.5"],
            ["--softcore-single-copy-threshold", "1.5"],
            ["--softcore-max-evalue", "0"],
        ]
        for option in invalid_options:
            with self.subTest(option=option):
                with self.assertRaises(ValueError):
                    pipeline_parameters_from_args(parser.parse_args(base + option))

    def test_preflight_checks_mcl_for_adaptive_mode(self) -> None:
        fake_backend = FakeBackend()
        with tempfile.TemporaryDirectory() as tmp:
            input_dir = Path(tmp) / "input"
            input_dir.mkdir()
            _write_fasta(input_dir / "g1.faa", ">G1|a\nMMMM\n")
            _write_fasta(input_dir / "g2.faa", ">G2|b\nMMMM\n")
            with (
                patch("nwnet.preflight.get_backend", return_value=fake_backend),
                patch("nwnet.preflight.check_mcl_available") as mocked_check_mcl,
            ):
                check_preflight(
                    PipelineParameters(input_dir=input_dir, output_dir=Path(tmp) / "output", mcl_mode="adaptive")
                )

        mocked_check_mcl.assert_called_once_with("mcl")

    def test_preflight_rejects_missing_input_directory(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(FileNotFoundError):
                check_preflight(
                    PipelineParameters(input_dir=Path(tmp) / "missing", output_dir=Path(tmp) / "output")
                )

    def test_preflight_rejects_single_fasta_input(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            input_dir = Path(tmp) / "input"
            input_dir.mkdir()
            _write_fasta(input_dir / "g1.faa", ">G1|a\nMMMM\n")
            with self.assertRaises(ValueError):
                check_preflight(
                    PipelineParameters(input_dir=input_dir, output_dir=Path(tmp) / "output")
                )

    def test_run_pipeline_rejects_bad_input_before_creating_output(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            output_dir = Path(tmp) / "output"
            with self.assertRaises(FileNotFoundError):
                run_full_pipeline(
                    PipelineParameters(input_dir=Path(tmp) / "missing", output_dir=output_dir)
                )
            self.assertFalse(output_dir.exists())

    def test_full_pipeline_connects_stage1_to_stage4(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            input_dir = root / "input"
            output_dir = root / "output"
            input_dir.mkdir()
            _write_fasta(input_dir / "g1.faa", ">G1|a\nMMMMMMMMMM\n")
            _write_fasta(input_dir / "g2.faa", ">G2|b\nMMMMMMMMMM\n")
            fake_backend = FakeBackend()

            with (
                patch("nwnet.preflight.get_backend", return_value=fake_backend),
                patch("nwnet.preflight.check_mcl_available"),
                patch("nwnet.initial_network.pipeline.get_backend", return_value=fake_backend),
            ):
                summary = run_full_pipeline(
                    PipelineParameters(
                        input_dir=input_dir,
                        output_dir=output_dir,
                        threads=4,
                        k=1,
                        min_cc_size_for_representatives=5,
                    )
                )

            self.assertEqual(summary["initial_network"]["initial_edge_count"], 2)
            self.assertEqual(summary["network_optimization"]["optimized_edge_count"], 1)
            self.assertEqual(summary["mcl"]["cluster_count"], 1)
            self.assertEqual(summary["orthogroups"]["orthogroup_count"], 1)
            self.assertTrue((output_dir / "intermediates" / "network_optimization" / "optimized_network.tsv").exists())
            self.assertTrue((output_dir / "intermediates" / "mcl" / "adaptive" / "clusters.tsv").exists())
            self.assertTrue((output_dir / "Orthogroups" / "Orthogroups.txt").exists())

    def test_full_pipeline_keeps_intermediates_by_default(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            input_dir = root / "input"
            output_dir = root / "output"
            input_dir.mkdir()
            _write_fasta(input_dir / "g1.faa", ">G1|a\nMMMMMMMMMM\n")
            _write_fasta(input_dir / "g2.faa", ">G2|b\nMMMMMMMMMM\n")
            fake_backend = FakeBackend()

            with (
                patch("nwnet.preflight.get_backend", return_value=fake_backend),
                patch("nwnet.preflight.check_mcl_available"),
                patch("nwnet.initial_network.pipeline.get_backend", return_value=fake_backend),
            ):
                run_full_pipeline(
                    PipelineParameters(
                        input_dir=input_dir,
                        output_dir=output_dir,
                        threads=4,
                        k=1,
                        min_cc_size_for_representatives=5,
                    )
                )

            self.assertTrue((output_dir / "nwnet.log").exists())
            self.assertTrue((output_dir / "Orthogroups" / "Orthogroups.txt").exists())
            self.assertTrue((output_dir / "intermediates" / "initial_network").exists())
            self.assertTrue((output_dir / "intermediates" / "network_optimization").exists())
            self.assertTrue((output_dir / "intermediates" / "mcl").exists())
            self.assertTrue((output_dir / "intermediates" / "alignments").exists())
            self.assertTrue((output_dir / "intermediates" / "mappings").exists())
            self.assertFalse((output_dir / "initial_network").exists())
            self.assertFalse((output_dir / "network_optimization").exists())
            self.assertFalse((output_dir / "mcl").exists())
            self.assertFalse((output_dir / "alignments").exists())
            self.assertFalse((output_dir / "mappings").exists())

    def test_full_pipeline_can_clean_intermediates_when_requested(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            input_dir = root / "input"
            output_dir = root / "output"
            input_dir.mkdir()
            _write_fasta(input_dir / "g1.faa", ">G1|a\nMMMMMMMMMM\n")
            _write_fasta(input_dir / "g2.faa", ">G2|b\nMMMMMMMMMM\n")
            fake_backend = FakeBackend()

            with (
                patch("nwnet.preflight.get_backend", return_value=fake_backend),
                patch("nwnet.preflight.check_mcl_available"),
                patch("nwnet.initial_network.pipeline.get_backend", return_value=fake_backend),
            ):
                run_full_pipeline(
                    PipelineParameters(
                        input_dir=input_dir,
                        output_dir=output_dir,
                        threads=4,
                        k=1,
                        min_cc_size_for_representatives=5,
                        clean_intermediates=True,
                    )
                )

            self.assertTrue((output_dir / "nwnet.log").exists())
            self.assertTrue((output_dir / "Orthogroups" / "Orthogroups.txt").exists())
            self.assertFalse((output_dir / "intermediates").exists())

    def test_full_pipeline_stops_when_final_results_exist_without_force(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            output_dir = root / "output"
            result_dir = output_dir / "Orthogroups"
            result_dir.mkdir(parents=True)
            (result_dir / "Orthogroups.txt").write_text("OG0000000: G1|a G2|b\n", encoding="utf-8")
            input_dir = root / "input"
            input_dir.mkdir()
            _write_fasta(input_dir / "g1.faa", ">G1|a\nMMMM\n")
            _write_fasta(input_dir / "g2.faa", ">G2|b\nMMMM\n")

            with self.assertRaises(ExistingResultsError):
                run_full_pipeline(PipelineParameters(input_dir=input_dir, output_dir=output_dir))

    def test_full_pipeline_runs_stage2_and_stage3_in_subprocess(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            input_dir = root / "input"
            input_dir.mkdir()
            _write_fasta(input_dir / "g1.faa", ">G1|a\nMMMM\n")
            _write_fasta(input_dir / "g2.faa", ">G2|b\nMMMM\n")
            with (
                patch("nwnet.pipeline.check_preflight"),
                patch("nwnet.pipeline.run_initial_network_pipeline", return_value={"initial_edge_count": 0}),
                patch(
                    "nwnet.pipeline.run_stage_subprocess",
                    side_effect=[
                        {"optimized_edge_count": 1},
                        {"cluster_count": 1},
                    ],
                ) as mocked_stage_subprocess,
                patch("nwnet.pipeline.run_orthogroup_pipeline", return_value={"orthogroup_count": 1}),
            ):
                summary = run_full_pipeline(PipelineParameters(input_dir=input_dir, output_dir=root / "output"))

            stage_keys = [call.args[1] for call in mocked_stage_subprocess.call_args_list]
            self.assertEqual(stage_keys, ["network_optimization", "mcl"])
            self.assertEqual(summary["network_optimization"]["optimized_edge_count"], 1)
            self.assertEqual(summary["mcl"]["cluster_count"], 1)

    def test_unassigned_makeup_alignment_recovers_orphan_proteins(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            input_dir = root / "input"
            output_dir = root / "output"
            input_dir.mkdir()
            _write_fasta(input_dir / "g1.faa", ">G1|a\nMMMMMMMMMM\n")
            _write_fasta(input_dir / "g2.faa", ">G2|b\nMMMMMMMMMM\n")
            _write_fasta(input_dir / "g3.faa", ">G3|orphan\nMMMMMMMMMM\n")

            class MakeupAwareFakeBackend(SearchBackend):
                name = "diamond"
                search_calls = 0

                def check_available(self) -> None:
                    return None

                def search(self, query_fasta: Path, subject_fasta: Path, work_dir: Path, threads: int, evalue: float) -> Path:
                    self.search_calls += 1
                    raw_hits = work_dir / "raw_hits.tsv"
                    query_text = query_fasta.read_text(encoding="utf-8")
                    subject_text = subject_fasta.read_text(encoding="utf-8")
                    if "unassigned_queries.faa" in query_fasta.name:
                        raw_hits.write_text("2|G3|orphan\t0|G1|a\t50.0\t10\t10\t10\t1e-20\t85\n", encoding="utf-8")
                    elif "G1|a" in query_text and "G2|b" in subject_text:
                        raw_hits.write_text("G1|a\tG2|b\t45.0\t10\t10\t10\t1e-20\t80\n", encoding="utf-8")
                    elif "G2|b" in query_text and "G1|a" in subject_text:
                        raw_hits.write_text("G2|b\tG1|a\t45.0\t10\t10\t10\t1e-20\t80\n", encoding="utf-8")
                    else:
                        raw_hits.write_text("", encoding="utf-8")
                    return raw_hits

            fake_backend = MakeupAwareFakeBackend()
            with patch("nwnet.initial_network.pipeline.get_backend", return_value=fake_backend):
                summary = run_pipeline(
                    InitialNetworkParameters(
                        input_dir=input_dir,
                        output_dir=output_dir,
                        threads=2,
                        k=2,
                        weighting="identity",
                        unassigned_makeup=True,
                    )
                )

            self.assertTrue(summary["unassigned_makeup_enabled"])
            self.assertEqual(summary["unassigned_makeup_hits_count"], 1)
            self.assertEqual(summary["initial_edge_count"], 3)
            network = output_dir / "initial_network" / "initial_protein_network.tsv"
            network_content = network.read_text(encoding="utf-8")
            self.assertIn("2\t0\t0.5", network_content)
            makeup_status = output_dir / "alignments" / "unassigned_makeup" / "status.json"
            self.assertTrue(makeup_status.exists())

    def test_unassigned_makeup_alignment_can_be_disabled(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            input_dir = root / "input"
            output_dir = root / "output"
            input_dir.mkdir()
            _write_fasta(input_dir / "g1.faa", ">G1|a\nMMMMMMMMMM\n")
            _write_fasta(input_dir / "g2.faa", ">G2|b\nMMMMMMMMMM\n")
            _write_fasta(input_dir / "g3.faa", ">G3|orphan\nMMMMMMMMMM\n")

            fake_backend = FakeBackend()
            with patch("nwnet.initial_network.pipeline.get_backend", return_value=fake_backend):
                summary = run_pipeline(
                    InitialNetworkParameters(
                        input_dir=input_dir,
                        output_dir=output_dir,
                        threads=2,
                        k=2,
                        unassigned_makeup=False,
                    )
                )

            self.assertFalse(summary["unassigned_makeup_enabled"])
            self.assertEqual(summary["unassigned_makeup_hits_count"], 0)
            self.assertFalse((output_dir / "alignments" / "unassigned_makeup").exists())


def _write_fasta(path: Path, text: str) -> Path:
    path.write_text(text, encoding="utf-8")
    return path


def _first_id(path: Path) -> str:
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            return line[1:].split()[0]
    raise AssertionError("missing FASTA header")


if __name__ == "__main__":
    unittest.main()
