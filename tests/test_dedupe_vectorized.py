import random
import unittest

from nwnet.network_optimization.base_filters import (
    deduplicate_undirected_edges,
    deduplicate_undirected_edges_reference,
)
from nwnet.network_optimization.graph_io import EdgeRecord, WeightedEdge
from nwnet.network_optimization.pipeline import apply_weight_discount


class DedupeVectorizedTests(unittest.TestCase):
    def test_matches_reference(self):
        for seed in range(6):
            rng = random.Random(seed)
            edges = [
                WeightedEdge(rng.randrange(40), rng.randrange(40), rng.choice([0.5, 1.0, 2.0, rng.random()]))
                for _ in range(500)
            ]
            self.assertEqual(deduplicate_undirected_edges_reference(edges), deduplicate_undirected_edges(edges))
            self.assertEqual(
                deduplicate_undirected_edges_reference(edges), deduplicate_undirected_edges(iter(edges))
            )

    def test_empty_and_only_self_loops(self):
        self.assertEqual(deduplicate_undirected_edges([]), [])
        self.assertEqual(deduplicate_undirected_edges([WeightedEdge(3, 3, 1.0)]), [])

    def test_discount_keeps_fields(self):
        record = EdgeRecord(1, 2, 4.0, 0.9, 0.8, 1e-5, 100.0)
        self.assertEqual(apply_weight_discount([record], 0.5), [EdgeRecord(1, 2, 2.0, 0.9, 0.8, 1e-5, 100.0)])
        self.assertEqual(apply_weight_discount([WeightedEdge(1, 2, 4.0)], 0.5), [WeightedEdge(1, 2, 2.0)])


if __name__ == "__main__":
    unittest.main()
