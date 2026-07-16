from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from nwnet.orthogroups.loader import read_proteins
from nwnet.orthogroups.pipeline import run_pipeline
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
