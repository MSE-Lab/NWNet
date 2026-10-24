from __future__ import annotations

import json
import math
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from nwnet.alignment import SearchBackend
from nwnet.alignment.hits import compute_weight
from nwnet.initial_network import InitialNetworkParameters, run_pipeline as run_stage1
from nwnet.network_optimization.pipeline import _resolve_weight, run_pipeline as run_stage2
from nwnet.parameters import NetworkOptimizationParameters
from nwnet.weighting.normbitscore import (
    fit_and_rewrite_initial_network,
    fit_pair,
    fit_per_pair,
    load_normalization_params,
    load_protein_lengths,
    normalize_bitscore,
    top_percentile_binning,
)


class NormalizedBitscoreUnitTests(unittest.TestCase):
    def test_compute_weight_uses_raw_bitscore_as_temporary_placeholder(self) -> None:
        self.assertEqual(compute_weight(50.0, 123.0, 1e-20, "normbitscore"), 123.0)

    def test_top_percentile_binning_returns_all_pairs_when_below_100(self) -> None:
        pairs = [(float(i), float(i)) for i in range(1, 50)]
        self.assertEqual(top_percentile_binning(pairs), pairs)

    def test_top_percentile_binning_keeps_only_top_scores_per_bin(self) -> None:
        # 120 pairs -> bin_size=20 (100<n<=1000). Within each bin, Lf is the bin index
        # (so bins don't overlap in Lf) and score increases with position in the bin;
        # only the single highest-score point per bin should survive a 95th-percentile cut.
        pairs = []
        for bin_index in range(6):
            for position in range(20):
                lf = float(bin_index * 100 + position)
                score = float(position + 1)
                pairs.append((lf, score))

        retained = top_percentile_binning(pairs, percentile=95.0)

        # Each bin of 20 should retain only the top ~5% (i.e. the highest-score point(s)).
        self.assertLessEqual(len(retained), 6 * 2)
        self.assertGreaterEqual(len(retained), 6)
        for _, score in retained:
            self.assertGreaterEqual(score, 19.0)

    def test_fit_pair_recovers_known_power_law(self) -> None:
        # Construct synthetic hits with S = 10 * Lf^0.5 (i.e. a=0.5, b=1.0) across a wide
        # range of lengths, well above the min-hits threshold.
        pairs = [(float(lf), 10.0 * math.sqrt(float(lf))) for lf in range(100, 100100, 100)]

        a, b, used_fallback = fit_pair(pairs)

        self.assertFalse(used_fallback)
        self.assertAlmostEqual(a, 0.5, places=3)
        self.assertAlmostEqual(b, 1.0, places=3)

    def test_fit_pair_falls_back_when_too_few_hits(self) -> None:
        pairs = [(100.0, 50.0), (200.0, 60.0)]

        a, b, used_fallback = fit_pair(pairs, min_hits=20, fallback=(0.5, 0.0))

        self.assertTrue(used_fallback)
        self.assertEqual((a, b), (0.5, 0.0))

    def test_fit_per_pair_groups_by_directed_genome_pair(self) -> None:
        records = [(0, 1, 10.0 * math.sqrt(float(lf)), float(lf), 1.0) for lf in range(100, 100100, 100)]
        records += [(1, 0, 5.0, 10.0, 10.0)]  # too few hits for this pair -> fallback

        ab_by_pair, stats = fit_per_pair(records)

        self.assertEqual(stats["total_pairs"], 2)
        self.assertEqual(stats["fitted_pairs"], 1)
        self.assertEqual(stats["fallback_pairs"], 1)
        a, b = ab_by_pair[(0, 1)]
        self.assertAlmostEqual(a, 0.5, places=3)
        self.assertEqual(ab_by_pair[(1, 0)], (0.5, 0.0))

    def test_normalize_bitscore_matches_manual_computation(self) -> None:
        bitscore, lq, lh, a, b = 100.0, 20.0, 30.0, 0.6, 0.2
        expected = bitscore / ((10.0**b) * ((lq * lh) ** a))

        self.assertAlmostEqual(normalize_bitscore(bitscore, lq, lh, a, b), expected, places=9)

    def test_normalize_bitscore_falls_back_on_invalid_input(self) -> None:
        self.assertEqual(normalize_bitscore(100.0, 0.0, 30.0, 0.5, 0.0), 100.0)
        self.assertEqual(normalize_bitscore(0.0, 20.0, 30.0, 0.5, 0.0), 0.0)

    def test_load_protein_lengths_reads_indexed_fasta(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            fasta = Path(tmp) / "proteins.faa"
            fasta.write_text(">0|G1|a\nMMMMM\nMM\n>1|G2|b\nAAA\n", encoding="utf-8")

            lengths = load_protein_lengths(fasta)

            self.assertEqual(lengths, {0: 7, 1: 3})

    def test_fit_and_rewrite_initial_network_rewrites_weight_column(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            network_path = root / "initial_protein_network.tsv"
            params_path = root / "normalization_params.json"

            lines = ["source_protein_index\ttarget_protein_index\tweight\tidentity\tcoverage\tevalue\tbitscore\n"]
            # 0 -> many proteins in genome 1, enough hits to fit a real (a,b).
            for i, lf in enumerate(range(100, 100100, 100)):
                bitscore = 10.0 * math.sqrt(float(lf))
                lines.append(f"0\t{1000 + i}\t{bitscore:.6g}\t90\t0.9\t1e-20\t{bitscore:.6g}\n")
            network_path.write_text("".join(lines), encoding="utf-8")

            genome_by_protein_index = {0: 0}
            length_by_protein_index = {0: 1}
            for i, lf in enumerate(range(100, 100100, 100)):
                genome_by_protein_index[1000 + i] = 1
                length_by_protein_index[1000 + i] = lf  # Lq=1 so Lf == lq*lh == length

            stats = fit_and_rewrite_initial_network(
                network_path,
                genome_by_protein_index,
                length_by_protein_index,
                params_path,
            )

            self.assertEqual(stats["fitted_pairs"], 1)
            self.assertEqual(stats["fallback_pairs"], 0)
            self.assertEqual(stats["fallback_edges"], 0)

            rewritten = network_path.read_text(encoding="utf-8").splitlines()
            header = rewritten[0].split("\t")
            weight_index = header.index("weight")
            first_row = rewritten[1].split("\t")
            # With a~0.5 and b~1.0 recovered, S/(10^b * Lf^a) should be close to 1.0 for every row.
            self.assertAlmostEqual(float(first_row[weight_index]), 1.0, delta=0.05)

            self.assertTrue(params_path.exists())
            params = json.loads(params_path.read_text(encoding="utf-8"))
            self.assertIn("0_1", params["ab_by_pair"])

            ab_by_pair, fallback = load_normalization_params(params_path)
            self.assertIn((0, 1), ab_by_pair)
            self.assertEqual(fallback, (0.5, 0.0))


class ResolveWeightTests(unittest.TestCase):
    class _FakeHit:
        def __init__(self, bitscore, query_length, subject_length, query_genome_index, subject_genome_index, weight):
            self.bitscore = bitscore
            self.query_length = query_length
            self.subject_length = subject_length
            self.query_genome_index = query_genome_index
            self.subject_genome_index = subject_genome_index
            self.weight = weight

    def test_resolve_weight_passthrough_for_non_normalized_weighting(self) -> None:
        hit = self._FakeHit(100.0, 50.0, 60.0, 0, 1, 0.9)
        self.assertEqual(_resolve_weight(hit, "bitscore", {}, (0.5, 0.0)), 0.9)

    def test_resolve_weight_normalizes_using_matching_pair(self) -> None:
        hit = self._FakeHit(100.0, 50.0, 60.0, 0, 1, 100.0)
        ab_by_pair = {(0, 1): (0.6, 0.2)}
        expected = normalize_bitscore(100.0, 50.0, 60.0, 0.6, 0.2)
        self.assertAlmostEqual(_resolve_weight(hit, "normbitscore", ab_by_pair, (0.5, 0.0)), expected)

    def test_resolve_weight_uses_fallback_when_pair_missing(self) -> None:
        hit = self._FakeHit(100.0, 50.0, 60.0, 2, 3, 100.0)
        expected = normalize_bitscore(100.0, 50.0, 60.0, 0.5, 0.0)
        self.assertAlmostEqual(_resolve_weight(hit, "normbitscore", {}, (0.5, 0.0)), expected)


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
        # query_length=10, subject_length=10 (fields[4], fields[5]), bitscore=80.
        raw_hits.write_text(
            f"{query_id}\t{subject_id}\t45.0\t10\t10\t10\t1e-20\t80\n",
            encoding="utf-8",
        )
        return raw_hits


class NormalizedBitscoreEndToEndTests(unittest.TestCase):
    def test_stage1_pipeline_rewrites_weight_and_persists_normalization_params(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            input_dir = root / "input"
            output_dir = root / "output"
            input_dir.mkdir()
            _write_fasta(input_dir / "g1.faa", ">G1|a\nMMMMMMMMMM\n")
            _write_fasta(input_dir / "g2.faa", ">G2|b\nMMMMMMMMMM\n")
            fake_backend = FakeBackend()

            with patch("nwnet.initial_network.pipeline.get_backend", return_value=fake_backend):
                summary = run_stage1(
                    InitialNetworkParameters(
                        input_dir=input_dir,
                        output_dir=output_dir,
                        threads=4,
                        k=1,
                        weighting="normbitscore",
                    )
                )

            self.assertIsNotNone(summary["normbitscore_stats"])
            params_path = output_dir / "initial_network" / "normalization_params.json"
            self.assertTrue(params_path.exists())

            network_path = output_dir / "initial_network" / "initial_protein_network.tsv"
            rows = network_path.read_text(encoding="utf-8").splitlines()[1:]
            self.assertTrue(rows)
            for row in rows:
                fields = row.split("\t")
                weight, bitscore = float(fields[2]), float(fields[-1])
                # Too few hits per genome pair (<20) -> fallback (a=0.5,b=0.0) is used, so
                # weight should equal bitscore / sqrt(Lq*Lh) = 80 / sqrt(100) = 8.0.
                self.assertAlmostEqual(weight, bitscore / math.sqrt(10.0 * 10.0))

    def test_stage2_normalizes_cross_cc_edges_using_persisted_params(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            intermediate_root = root / "intermediates"
            initial_network_dir = intermediate_root / "initial_network"
            initial_network_dir.mkdir(parents=True)
            proteins_tsv = intermediate_root / "mappings" / "proteins.tsv"
            sequence_fasta = intermediate_root / "mappings" / "protein_sequences.faa"
            output_dir = intermediate_root / "network_optimization"

            _write_proteins_tsv(proteins_tsv, genome_count=4)
            sequence_fasta.parent.mkdir(parents=True, exist_ok=True)
            sequence_fasta.write_text(
                "".join(f">{i}|G{i}|p{i}\nMMMMMMMMMM\n" for i in range(4)),
                encoding="utf-8",
            )

            initial_network = initial_network_dir / "initial_protein_network.tsv"
            # Two separate base-network edges create two separate connected components
            # (CC_A={0,2}, CC_B={1,3}); both nodes of each size-2 CC become representatives,
            # so the representative alignment below can produce a genuine cross-CC edge
            # between protein 2 (genome 2) and protein 3 (genome 3).
            initial_network.write_text(
                "source_protein_index\ttarget_protein_index\tweight\tidentity\tcoverage\tevalue\tbitscore\n"
                "0\t2\t80\t90\t0.9\t1e-20\t80\n"
                "1\t3\t80\t90\t0.9\t1e-20\t80\n",
                encoding="utf-8",
            )
            (initial_network_dir / "normalization_params.json").write_text(
                json.dumps(
                    {
                        "min_hits": 20,
                        "percentile": 95.0,
                        "fallback_a": 0.5,
                        "fallback_b": 0.0,
                        "ab_by_pair": {"2_3": [0.6, 0.2]},
                    }
                ),
                encoding="utf-8",
            )

            class CrossCcFakeBackend(SearchBackend):
                name = "diamond"

                def check_available(self) -> None:
                    return None

                def search(self, query_fasta, subject_fasta, work_dir, threads, evalue):
                    work_dir.mkdir(parents=True, exist_ok=True)
                    raw_hits = work_dir / "raw_hits.tsv"
                    raw_hits.write_text("2|G2|p2\t3|G3|p3\t45.0\t10\t10\t10\t1e-20\t100\n", encoding="utf-8")
                    return raw_hits

            fake_backend = CrossCcFakeBackend()
            with patch("nwnet.network_optimization.pipeline.get_backend", return_value=fake_backend):
                run_stage2(
                    NetworkOptimizationParameters(
                        input_network=initial_network,
                        proteins_tsv=proteins_tsv,
                        sequence_fasta=sequence_fasta,
                        output_dir=output_dir,
                        network_method="cutoff",
                        min_cc_size_for_representatives=1,
                        min_weight=0.0,
                        weighting="normbitscore",
                    )
                )

            representative_hits = (output_dir / "representative_hits.tsv").read_text(encoding="utf-8")
            expected_weight = normalize_bitscore(100.0, 10.0, 10.0, 0.6, 0.2)
            self.assertIn(f"{expected_weight:.6g}", representative_hits)


def _write_fasta(path: Path, text: str) -> Path:
    path.write_text(text, encoding="utf-8")
    return path


def _first_id(path: Path) -> str:
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            return line[1:].split()[0]
    raise AssertionError("missing FASTA header")


def _write_proteins_tsv(path: Path, genome_count: int) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = ["protein_index\tprotein_id\tgenome_index\tgenome_id\tlocal_protein_id\n"]
    for index in range(genome_count):
        lines.append(f"{index}\tG{index}|p{index}\t{index}\tG{index}\tp{index}\n")
    path.write_text("".join(lines), encoding="utf-8")


if __name__ == "__main__":
    unittest.main()
