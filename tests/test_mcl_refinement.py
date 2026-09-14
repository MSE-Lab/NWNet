from __future__ import annotations

import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from nwnet.mcl.refinement import refine_subclusters, write_merge_records, MergeRecord


class TestPostMclRefinement(unittest.TestCase):
    def test_single_subcluster_no_merge(self) -> None:
        subclusters = [[1, 2, 3]]
        edges = [(1, 2, 10.0), (2, 3, 10.0)]
        refined, records = refine_subclusters(
            cc_id=0,
            subclusters=subclusters,
            edges=edges,
        )
        self.assertEqual(refined, [[1, 2, 3]])
        self.assertEqual(len(records), 0)

    def test_high_connectivity_triggers_merge(self) -> None:
        # Two subclusters: {1, 2} and {3, 4}
        # Intra edges: (1, 2)=10.0, (3, 4)=10.0
        # Inter edges: (1, 3)=8.0, (2, 4)=8.0 -> total inter = 16.0
        # Connectivity = 16.0 / sqrt(10.0 * 10.0) = 1.6 >= 0.5 -> should merge
        subclusters = [[1, 2], [3, 4]]
        edges = [
            (1, 2, 10.0),
            (3, 4, 10.0),
            (1, 3, 8.0),
            (2, 4, 8.0),
        ]
        refined, records = refine_subclusters(
            cc_id=1,
            subclusters=subclusters,
            edges=edges,
            min_connectivity=0.5,
        )
        self.assertEqual(len(refined), 1)
        self.assertEqual(refined[0], [1, 2, 3, 4])
        self.assertEqual(len(records), 1)
        self.assertEqual(records[0].cc_id, 1)
        self.assertTrue("high_connectivity" in records[0].reason)

    def test_low_connectivity_distinct_families_no_merge(self) -> None:
        # Two genuine subclusters: {1, 2, 3} and {4, 5, 6}
        # Intra edges: 30.0 each
        # Inter edges: (3, 4)=1.0 -> connectivity = 1.0 / 30.0 = 0.033 < 0.5
        subclusters = [[1, 2, 3], [4, 5, 6]]
        edges = [
            (1, 2, 15.0), (2, 3, 15.0),
            (4, 5, 15.0), (5, 6, 15.0),
            (3, 4, 1.0),
        ]
        protein_to_genome = [0, 0, 1, 2, 0, 1, 2]
        refined, records = refine_subclusters(
            cc_id=2,
            subclusters=subclusters,
            edges=edges,
            protein_to_genome=protein_to_genome,
            min_connectivity=0.5,
            min_genome_jaccard=0.8,
        )
        self.assertEqual(len(refined), 2)
        self.assertEqual(len(records), 0)

    def test_genome_overlap_connectivity_merge(self) -> None:
        # Two subclusters with moderate connectivity (0.35) and 100% genome overlap
        subclusters = [[1, 2], [3, 4]]
        # 1 and 3 are in genome 0, 2 and 4 are in genome 1
        protein_to_genome = [-1, 0, 1, 0, 1]
        edges = [
            (1, 2, 10.0),
            (3, 4, 10.0),
            (1, 4, 3.5),
        ]
        # Inter = 3.5, denom = 10.0 -> conn = 0.35
        # Genome Jaccard = 2 / 2 = 1.0 >= 0.8, conn >= 0.25 (0.5 * 0.5)
        refined, records = refine_subclusters(
            cc_id=3,
            subclusters=subclusters,
            edges=edges,
            protein_to_genome=protein_to_genome,
            min_connectivity=0.5,
            min_genome_jaccard=0.8,
        )
        self.assertEqual(len(refined), 1)
        self.assertEqual(refined[0], [1, 2, 3, 4])
        self.assertEqual(len(records), 1)
        self.assertTrue("genome_overlap" in records[0].reason)

    def test_write_merge_records(self) -> None:
        with TemporaryDirectory() as tmp_dir:
            out_file = Path(tmp_dir) / "merges.tsv"
            records = [
                MergeRecord(
                    cc_id=1,
                    cluster_a=0,
                    cluster_b=1,
                    size_a=10,
                    size_b=12,
                    connectivity=0.75,
                    genome_jaccard=0.9,
                    reason="test_merge",
                )
            ]
            write_merge_records(out_file, records)
            self.assertTrue(out_file.exists())
            content = out_file.read_text(encoding="utf-8")
            self.assertIn("test_merge", content)
            self.assertIn("0.7500", content)


if __name__ == "__main__":
    unittest.main()
