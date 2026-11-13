import random
import tempfile
import unittest
from pathlib import Path

from nwnet.weighting import normbitscore as nb


def _make_network(path: Path, seed: int):
    rng = random.Random(seed)
    genomes = {i: i % 5 for i in range(400)}
    lengths = {i: rng.randrange(50, 900) for i in range(400)}
    lengths[7] = 0
    lines = ["source_protein_index\ttarget_protein_index\tweight\tidentity\tcoverage\tevalue\tbitscore"]
    for _ in range(12000):
        a, b = rng.randrange(400), rng.randrange(400)
        score = rng.choice([0.0, -1.0, rng.random() * 800 + 10])
        lines.append(f"{a}\t{b}\t{score:.6g}\t90\t0.9\t1e-05\t{score:.6g}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return genomes, lengths


class FastNormbitscoreTests(unittest.TestCase):
    def test_fast_matches_legacy(self):
        for seed in range(3):
            with tempfile.TemporaryDirectory() as tmp:
                tmp = Path(tmp)
                fast_path, legacy_path = tmp / "fast.tsv", tmp / "legacy.tsv"
                genomes, lengths = _make_network(fast_path, seed)
                legacy_path.write_bytes(fast_path.read_bytes())
                fast_stats = nb._fast_fit_and_rewrite(
                    fast_path, genomes, lengths, tmp / "fast.json", 20, 95.0, (0.5, 0.0)
                )
                legacy_stats = nb._fit_and_rewrite_initial_network_legacy(
                    legacy_path, genomes, lengths, tmp / "legacy.json", 20, 95.0, (0.5, 0.0)
                )
                self.assertEqual(fast_stats, legacy_stats)
                self.assertEqual(fast_path.read_text(), legacy_path.read_text())
                self.assertEqual((tmp / "fast.json").read_text(), (tmp / "legacy.json").read_text())


if __name__ == "__main__":
    unittest.main()
