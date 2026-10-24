from __future__ import annotations

import tempfile
import unittest
from pathlib import Path
from unittest.mock import MagicMock, patch

from nwnet.core.io_utils import read_json
from nwnet.orthogroups.loader import GenomeInfo, ProteinInfo, read_proteins
from nwnet.orthogroups.pipeline import run_pipeline
from nwnet.orthogroups.rescue import (
    SoftCoreRescueRecord,
    identify_candidate_softcore_clusters,
    rescue_softcore_clusters,
)
from nwnet.parameters import OrthogroupParameters


class Stage4Tests(unittest.TestCase):
    def test_orthogroup_outputs_are_sorted_and_complete(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            genomes = root / "genomes.tsv"
            proteins = root / "proteins.tsv"
            clusters = root / "clusters.tsv"
            output = root / "Orthogroups"

            genomes.write_text(
                "genome_index\tgenome_id\tfasta_path\n"
                "0\tG1\tg1.faa\n"
                "1\tG2\tg2.faa\n"
                "2\tG3\tg3.faa\n",
                encoding="utf-8",
            )
            proteins.write_text(
                "protein_index\tprotein_id\tgenome_index\tgenome_id\tlocal_protein_id\n"
                "0\tG1|a\t0\tG1\ta\n"
                "1\tG2|b\t1\tG2\tb\n"
                "2\tG3|c\t2\tG3\tc\n"
                "3\tG1|d\t0\tG1\td\n"
                "4\tG2|e\t1\tG2\te\n"
                "5\tG3|f\t2\tG3\tf\n"
                "6\tG1|x\t0\tG1\tx\n",
                encoding="utf-8",
            )
            clusters.write_text(
                "cluster_id\tprotein_index\n"
                "5\t3\n"
                "5\t4\n"
                "1\t0\n"
                "1\t1\n"
                "1\t2\n"
                "9\t6\n",
                encoding="utf-8",
            )

            summary = run_pipeline(
                OrthogroupParameters(
                    clusters_tsv=clusters,
                    genomes_tsv=genomes,
                    proteins_tsv=proteins,
                    output_dir=output,
                    benchmark_export="pairwise",
                )
            )

            self.assertEqual(summary["orthogroup_count"], 2)
            self.assertEqual(summary["unassigned_gene_count"], 2)
            self.assertEqual(summary["singlecopy_orthogroup_count"], 1)
            orthogroups = (output / "Orthogroups.txt").read_text(encoding="utf-8").splitlines()
            self.assertEqual(orthogroups[0], "OG0000000: G1|a G2|b G3|c")
            self.assertEqual(orthogroups[1], "OG0000001: G1|d G2|e")
            self.assertNotIn("G1|x", "\n".join(orthogroups))
            summary_text = (output / "Summary.txt").read_text(encoding="utf-8")
            self.assertIn("Core\t>=99%\t1", summary_text)
            self.assertIn("Shell\t>=15% and <95%\t1", summary_text)
            singlecopy = (output / "Singlecopy.csv").read_text(encoding="utf-8")
            self.assertIn("OG0000000,G1|a,G2|b,G3|c", singlecopy)
            unassigned = (output / "UnassignedGenes.txt").read_text(encoding="utf-8").splitlines()
            self.assertEqual(unassigned, ["G1|x", "G3|f"])
            gene_count = (output / "Orthogroups.GeneCount.tsv").read_text(encoding="utf-8")
            self.assertIn("OG0000000\t1\t1\t1\t3", gene_count)
            pairs = (output / "Benchmark" / "ortholog_pairs.tsv").read_text(encoding="utf-8").splitlines()
            self.assertIn("G1|a\tG2|b", pairs)
            self.assertNotIn("G1|a\tG1|d", pairs)
            stats = read_json(output / "OutputStats.json")
            self.assertEqual(stats["singlecopy_orthogroup_count"], 1)
            self.assertEqual(stats["softcore_rescued_count"], 0)

    def test_output_stats_records_the_softcore_rescued_count(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            genomes = root / "genomes.tsv"
            proteins = root / "proteins.tsv"
            clusters = root / "clusters.tsv"
            sequences = root / "protein_sequences.faa"
            output = root / "Orthogroups" / "Orthogroups"

            genomes.write_text(
                "genome_index\tgenome_id\tfasta_path\n0\tG1\tg1.faa\n1\tG2\tg2.faa\n",
                encoding="utf-8",
            )
            proteins.write_text(
                "protein_index\tprotein_id\tgenome_index\tgenome_id\tlocal_protein_id\n"
                "0\tG1|a\t0\tG1\ta\n"
                "1\tG2|b\t1\tG2\tb\n",
                encoding="utf-8",
            )
            clusters.write_text("cluster_id\tprotein_index\n1\t0\n1\t1\n", encoding="utf-8")
            sequences.write_text(">0|G1|a\nMMMM\n>1|G2|b\nMMMM\n", encoding="utf-8")

            record = SoftCoreRescueRecord(
                cluster_id=1,
                protein_index=1,
                protein_id="G2|b",
                genome_index=1,
                genome_id="G2",
                representative_protein_index=0,
                representative_protein_id="G1|a",
                bitscore=80.0,
                identity=95.0,
                coverage=0.9,
                evalue=1e-20,
            )
            with patch(
                "nwnet.orthogroups.pipeline.rescue_softcore_clusters",
                return_value=({1: [0, 1]}, [record]),
            ):
                summary = run_pipeline(
                    OrthogroupParameters(
                        clusters_tsv=clusters,
                        genomes_tsv=genomes,
                        proteins_tsv=proteins,
                        output_dir=output,
                        sequence_fasta=sequences,
                        softcore_rescue=True,
                    )
                )

            self.assertEqual(summary["softcore_rescued_count"], 1)
            stats = read_json(output / "OutputStats.json")
            self.assertEqual(stats["softcore_rescued_count"], 1)
            self.assertTrue((output / "SoftCore_Rescued.tsv").exists())

    def test_identify_candidate_softcore_clusters(self) -> None:
        # 20 genomes: cluster covering 19 genomes (95%) is candidate
        proteins = {
            i: ProteinInfo(protein_index=i, protein_id=f"P_{i}", genome_index=i)
            for i in range(20)
        }
        # Cluster 1 covers genomes 0..18 (19/20 = 0.95), missing genome 19
        clusters = {
            1: list(range(19)),
            2: list(range(20)),  # Full core, not candidate
            3: list(range(5)),   # Low coverage, not candidate
        }

        candidates = identify_candidate_softcore_clusters(
            clusters,
            proteins,
            total_genomes=20,
            coverage_threshold=0.95,
            single_copy_threshold=0.90,
        )
        self.assertEqual(len(candidates), 1)
        self.assertEqual(candidates[0].cluster_id, 1)
        self.assertEqual(candidates[0].missing_genomes, {19})

    @patch("nwnet.orthogroups.rescue.get_backend")
    def test_rescue_softcore_clusters_success(self, mock_get_backend: MagicMock) -> None:
        mock_backend = MagicMock()
        mock_get_backend.return_value = mock_backend

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            raw_hits_file = root / "rescue" / "raw_hits.tsv"
            raw_hits_file.parent.mkdir(parents=True, exist_ok=True)
            # fields: qseqid, sseqid, pident, length, qlen, slen, evalue, bitscore
            raw_hits_file.write_text("19|19\t0|1\t95.0\t100\t100\t100\t1e-30\t250.0\n", encoding="utf-8")
            mock_backend.search.return_value = raw_hits_file

            fasta = root / "protein_sequences.faa"
            with fasta.open("w") as f:
                for i in range(20):
                    f.write(f">{i}|P_{i}\n{'ACDEFGHIKLMNPQRSTVWY' * 5}\n")

            genomes = [GenomeInfo(genome_index=i, genome_id=f"G{i}", fasta_path=f"g{i}.faa") for i in range(20)]
            proteins = {
                i: ProteinInfo(protein_index=i, protein_id=f"G{i}|P_{i}", genome_index=i)
                for i in range(20)
            }
            # Cluster 1 has 19 proteins (genomes 0..18), missing genome 19
            clusters = {1: list(range(19))}

            updated_clusters, records = rescue_softcore_clusters(
                clusters=clusters,
                genomes=genomes,
                proteins=proteins,
                sequence_fasta=fasta,
                rescue_dir=root / "rescue",
                coverage_threshold=0.95,
                single_copy_threshold=0.90,
            )

            self.assertEqual(len(records), 1)
            self.assertEqual(records[0].cluster_id, 1)
            self.assertEqual(records[0].protein_index, 19)
            self.assertEqual(records[0].genome_index, 19)
            # Now cluster 1 has 20 proteins (100% Core)
            self.assertEqual(len(updated_clusters[1]), 20)
            self.assertIn(19, updated_clusters[1])

    def test_read_proteins_keeps_only_orthogroup_required_fields(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            proteins = Path(tmp) / "proteins.tsv"
            proteins.write_text(
                "protein_index\tprotein_id\tgenome_index\tgenome_id\tlocal_protein_id\n"
                "0\tG1|a\t0\tG1\ta\n",
                encoding="utf-8",
            )

            records = read_proteins(proteins)

            self.assertEqual(records[0].protein_id, "G1|a")
            self.assertEqual(records[0].genome_index, 0)
            self.assertFalse(hasattr(records[0], "genome_id"))


if __name__ == "__main__":
    unittest.main()
