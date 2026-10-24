from __future__ import annotations

import random
import shutil
import tempfile
import unittest
from pathlib import Path

from nwnet.cli import main
from nwnet.compare.loader import ClusterSet
from nwnet.pan.loader import PanGenomeData
from nwnet.phylo.concat import GenePartition, concatenate_alignments, parse_alignment
from nwnet.phylo.external import ExternalToolError, find_executable
from nwnet.phylo.loader import (
    detect_alphabet,
    extract_gene_records,
    load_gene_sequences,
    resolve_gene_sequence,
    select_single_copy_genes,
)


def _make_data(clusters: dict[str, list[str]]) -> PanGenomeData:
    cluster_set = ClusterSet(name="Test", clusters=clusters)
    gene_to_genome: dict[str, str] = {}
    for genes in clusters.values():
        for gene in genes:
            gene_to_genome[gene] = gene.split("_", 1)[0]
    genomes = sorted(set(gene_to_genome.values()))
    return PanGenomeData(cluster_set=cluster_set, gene_to_genome=gene_to_genome, genomes=genomes)


def _make_qualified_data(clusters: dict[str, list[str]]) -> PanGenomeData:
    """Build PanGenomeData for NWNet-style '<genome_id>|<local_id>' protein IDs."""
    cluster_set = ClusterSet(name="Test", clusters=clusters)
    gene_to_genome: dict[str, str] = {}
    for genes in clusters.values():
        for gene in genes:
            gene_to_genome[gene] = gene.split("|", 1)[0]
    genomes = sorted(set(gene_to_genome.values()))
    return PanGenomeData(cluster_set=cluster_set, gene_to_genome=gene_to_genome, genomes=genomes)


def _find_tool(name: str) -> str | None:
    return shutil.which(name)


class TestPhyloConcat(unittest.TestCase):
    def test_concatenate_alignments_orders_by_cluster_id(self) -> None:
        alignments = {
            "OG0000001": {"G1": "AAA", "G2": "AAT"},
            "OG0000000": {"G1": "CC-", "G2": "CCC"},
        }
        supermatrix, partitions = concatenate_alignments(alignments, ["G1", "G2"])
        self.assertEqual(supermatrix["G1"], "CC-AAA")
        self.assertEqual(supermatrix["G2"], "CCCAAT")
        self.assertEqual([p.cluster_id for p in partitions], ["OG0000000", "OG0000001"])
        self.assertEqual(partitions[0], GenePartition(cluster_id="OG0000000", start=1, end=3, length=3))
        self.assertEqual(partitions[1], GenePartition(cluster_id="OG0000001", start=4, end=6, length=3))

    def test_concatenate_alignments_pads_missing_genome_with_gaps(self) -> None:
        alignments = {"OG0000000": {"G1": "AAAA"}}
        supermatrix, partitions = concatenate_alignments(alignments, ["G1", "G2"])
        self.assertEqual(supermatrix["G1"], "AAAA")
        self.assertEqual(supermatrix["G2"], "----")
        self.assertEqual(partitions[0].length, 4)

    def test_concatenate_alignments_inconsistent_length_raises(self) -> None:
        alignments = {"OG0000000": {"G1": "AAA", "G2": "AA"}}
        with self.assertRaises(ValueError):
            concatenate_alignments(alignments, ["G1", "G2"])

    def test_parse_alignment_roundtrip(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "aln.fasta"
            path.write_text(">G1\nAA--CC\n>G2\nAAGGCC\n", encoding="utf-8")
            parsed = parse_alignment(path)
            self.assertEqual(parsed, {"G1": "AA--CC", "G2": "AAGGCC"})


class TestPhyloLoader(unittest.TestCase):
    def setUp(self) -> None:
        self.tmp_dir = tempfile.mkdtemp()

    def tearDown(self) -> None:
        shutil.rmtree(self.tmp_dir, ignore_errors=True)

    def _write_fasta(self, genome: str, records: dict[str, str]) -> None:
        path = Path(self.tmp_dir) / f"{genome}.faa"
        with path.open("w", encoding="utf-8") as fh:
            for gid, seq in records.items():
                fh.write(f">{gid}\n{seq}\n")

    def test_load_gene_sequences_across_multiple_fasta_files(self) -> None:
        self._write_fasta("G1", {"G1_0": "MKV", "G1_1": "MKL"})
        self._write_fasta("G2", {"G2_0": "MKV"})
        sequences = load_gene_sequences(self.tmp_dir)
        self.assertEqual(sequences["G1_0"], "MKV")
        self.assertEqual(sequences["G2_0"], "MKV")
        self.assertEqual(len(sequences), 3)

    def test_load_gene_sequences_duplicate_gene_id_raises(self) -> None:
        self._write_fasta("G1", {"DUP": "MKV"})
        (Path(self.tmp_dir) / "G2.faa").write_text(">DUP\nMKL\n", encoding="utf-8")
        with self.assertRaises(ValueError):
            load_gene_sequences(self.tmp_dir)

    def test_select_single_copy_genes_subsamples_deterministically(self) -> None:
        genes = [f"OG{i:03d}" for i in range(20)]
        selected_a = select_single_copy_genes(genes, max_genes=5, seed=7)
        selected_b = select_single_copy_genes(genes, max_genes=5, seed=7)
        self.assertEqual(selected_a, selected_b)
        self.assertEqual(len(selected_a), 5)
        self.assertTrue(set(selected_a).issubset(set(genes)))

    def test_select_single_copy_genes_no_subsampling_when_under_max(self) -> None:
        genes = ["OG1", "OG2"]
        self.assertEqual(select_single_copy_genes(genes, max_genes=10), genes)

    def test_extract_gene_records_skips_missing_sequences(self) -> None:
        clusters = {
            "OG0": ["G1_0", "G2_0"],
            "OG1": ["G1_1", "G2_1"],
        }
        data = _make_data(clusters)
        sequences = {"G1_0": "MKV", "G2_0": "MKL"}  # OG1 sequences missing
        records, skipped = extract_gene_records(data, ["OG0", "OG1"], sequences)
        self.assertIn("OG0", records)
        self.assertEqual(records["OG0"], {"G1_0": "MKV", "G2_0": "MKL"})
        self.assertEqual(skipped, ["OG1"])

    def test_resolve_gene_sequence_falls_back_to_local_id(self) -> None:
        sequences = {"G1_0": "MKV"}
        self.assertEqual(resolve_gene_sequence(sequences, "G1_0"), "MKV")
        self.assertEqual(resolve_gene_sequence(sequences, "G1|G1_0"), "MKV")
        self.assertIsNone(resolve_gene_sequence(sequences, "G1|missing"))
        self.assertIsNone(resolve_gene_sequence(sequences, "missing"))

    def test_resolve_gene_sequence_prefers_exact_match(self) -> None:
        sequences = {"G1|G1_0": "MKV", "G1_0": "MKL"}
        self.assertEqual(resolve_gene_sequence(sequences, "G1|G1_0"), "MKV")

    def test_extract_gene_records_matches_nwnet_qualified_ids(self) -> None:
        # `nwnet run` writes '<genome_id>|<local_id>' into Orthogroups.txt while the
        # source FASTA files only carry the local ID.
        clusters = {"OG0": ["G1|G1_0", "G2|G2_0"]}
        data = _make_qualified_data(clusters)
        sequences = {"G1_0": "MKV", "G2_0": "MKL"}
        records, skipped = extract_gene_records(data, ["OG0"], sequences)
        self.assertEqual(skipped, [])
        self.assertEqual(records["OG0"], {"G1|G1_0": "MKV", "G2|G2_0": "MKL"})

    def test_detect_alphabet_protein_vs_nucleotide(self) -> None:
        protein_seqs = {"g1": "MKLVFWY", "g2": "ACDEFGH"}
        nt_seqs = {"g1": "ACGTACGTACGT", "g2": "ACGTACGTACGT"}
        self.assertFalse(detect_alphabet(protein_seqs).is_nucleotide)
        self.assertTrue(detect_alphabet(nt_seqs).is_nucleotide)


class TestPhyloExternal(unittest.TestCase):
    def test_find_executable_raises_when_missing(self) -> None:
        with self.assertRaises(ExternalToolError):
            find_executable("definitely_not_a_real_tool_xyz")

    def test_find_executable_resolves_python(self) -> None:
        # `python3` should be available in virtually any test environment.
        import sys

        resolved = find_executable("python3", override=sys.executable)
        self.assertTrue(Path(resolved).exists())


@unittest.skipUnless(
    _find_tool("mafft") and _find_tool("trimal") and _find_tool("FastTree"),
    "mafft/trimal/FastTree not available on PATH; skipping end-to-end phylo integration test.",
)
class TestPhyloEndToEndCli(unittest.TestCase):
    def setUp(self) -> None:
        self.tmp_dir = Path(tempfile.mkdtemp())
        self.genomes_dir = self.tmp_dir / "genomes"
        self.genomes_dir.mkdir()
        self.output_dir = self.tmp_dir / "out"

        random.seed(1)
        aa = "ACDEFGHIKLMNPQRSTVWY"
        genomes = ["G1", "G2", "G3", "G4", "G5"]
        n_genes = 6
        base_seqs = ["".join(random.choice(aa) for _ in range(80)) for _ in range(n_genes)]

        clusters: dict[str, list[str]] = {f"OG{i:07d}": [] for i in range(n_genes)}
        for genome in genomes:
            records = {}
            for gi in range(n_genes):
                seq = list(base_seqs[gi])
                for _ in range(3):
                    pos = random.randrange(len(seq))
                    seq[pos] = random.choice(aa)
                gene_id = f"{genome}_{gi}"
                records[gene_id] = "".join(seq)
                clusters[f"OG{gi:07d}"].append(gene_id)
            with (self.genomes_dir / f"{genome}.faa").open("w", encoding="utf-8") as fh:
                for gid, seq in records.items():
                    fh.write(f">{gid}\n{seq}\n")

        self.orthogroups_path = self.tmp_dir / "Orthogroups.txt"
        with self.orthogroups_path.open("w", encoding="utf-8") as fh:
            for cid, genes in clusters.items():
                fh.write(f"{cid}: " + " ".join(genes) + "\n")

    def tearDown(self) -> None:
        shutil.rmtree(self.tmp_dir, ignore_errors=True)

    def test_cli_phylo_end_to_end(self) -> None:
        rc = main(
            [
                "phylo",
                "-i",
                str(self.orthogroups_path),
                "--fasta-dir",
                str(self.genomes_dir),
                "-o",
                str(self.output_dir),
                "--genome-delimiter",
                "_",
                "--min-genes",
                "4",
                "--jobs",
                "2",
                "--force",
            ]
        )
        self.assertEqual(rc, 0)
        self.assertTrue((self.output_dir / "supermatrix.fasta").exists())
        self.assertTrue((self.output_dir / "tree.nwk").exists())
        self.assertTrue((self.output_dir / "partitions.txt").exists())
        self.assertTrue((self.output_dir / "report.md").exists())
        self.assertTrue((self.output_dir / "summary.json").exists())

        tree_text = (self.output_dir / "tree.nwk").read_text(encoding="utf-8").strip()
        self.assertTrue(tree_text.endswith(";"))
        for genome in ("G1", "G2", "G3", "G4", "G5"):
            self.assertIn(genome, tree_text)


if __name__ == "__main__":
    unittest.main()
