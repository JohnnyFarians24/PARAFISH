"""PERMANOVA on the full Aitchison distance, with seeded permutations (plan task 0.5).

The Aitchison PERMANOVA and the distance-matrix export were computed from the two
plotted principal components, i.e. on the share of the distance those two axes explain,
and the permutations had no seed (thesis sections 4.6 and 4.7.2). These tests compare
both against the full CLR distance computed independently, and pin the seed.
"""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

import numpy as np
from scipy.spatial.distance import pdist, squareform
from skbio.stats.distance import DistanceMatrix
from skbio.stats.distance import permanova as skbio_permanova

from analysis.ordination import PERMANOVA_SEED, clr, filter_features, ordinate, permanova, write_distance_matrix


def _many_dimensions(seed: int = 3, per_group: int = 4):
    """Two groups that differ along many features, so two axes cannot hold the distance."""
    rng = np.random.default_rng(seed)
    base_a = rng.dirichlet(np.ones(12))
    base_b = rng.dirichlet(np.ones(12))
    rows = [rng.multinomial(5_000, rng.dirichlet(base * 60)) for base in [base_a] * per_group + [base_b] * per_group]
    counts = np.asarray(rows, dtype=float)
    samples = [f"A{i}" for i in range(per_group)] + [f"B{i}" for i in range(per_group)]
    features = [f"OTU{i}" for i in range(1, 13)]
    return counts, samples, features


def _full_aitchison(counts, samples, features) -> DistanceMatrix:
    kept, _ = filter_features(counts, features)
    return DistanceMatrix(squareform(pdist(clr(kept))), ids=samples)


class FullAitchisonDistanceTests(unittest.TestCase):
    def setUp(self):
        self.counts, self.samples, self.features = _many_dimensions()
        self.result = ordinate(self.counts, self.samples, self.features)
        self.groups = {sample: sample[0] for sample in self.samples}

    def test_the_two_plotted_axes_do_not_hold_the_whole_distance(self):
        """Guard on the fixture: if two axes held everything, the tests below prove nothing."""
        self.assertLess(float(self.result["explained"][:2].sum()), 0.95)

    def test_the_ordination_carries_the_full_clr_distance(self):
        expected = _full_aitchison(self.counts, self.samples, self.features)
        np.testing.assert_allclose(np.asarray(self.result["distance_matrix"].data), expected.data, rtol=1e-12, atol=1e-12)

    def test_permanova_tests_the_full_distance(self):
        expected = skbio_permanova(_full_aitchison(self.counts, self.samples, self.features), [self.groups[s] for s in self.samples], permutations=999, seed=PERMANOVA_SEED)
        stats = permanova(self.result, self.groups)
        self.assertAlmostEqual(stats["pseudo_f"], float(expected["test statistic"]), places=10)
        self.assertEqual(stats["p_value"], float(expected["p-value"]))

    def test_the_exported_distance_is_the_full_distance(self):
        expected = _full_aitchison(self.counts, self.samples, self.features)
        with tempfile.TemporaryDirectory() as d:
            path = write_distance_matrix(self.result, Path(d) / "dist.tsv")
            rows = [line.split("\t") for line in path.read_text(encoding="utf-8").splitlines()]
        exported = np.array([[float(value) for value in row[1:]] for row in rows[1:]])
        np.testing.assert_allclose(exported, expected.data, atol=1e-6)


class SeededPermutationTests(unittest.TestCase):
    def test_the_seed_is_reported_and_the_p_value_is_repeatable(self):
        counts, samples, features = _many_dimensions(seed=11)
        result = ordinate(counts, samples, features)
        groups = {sample: sample[0] for sample in samples}
        first = permanova(result, groups)
        second = permanova(result, groups)
        self.assertEqual(first["seed"], PERMANOVA_SEED)
        self.assertEqual(first["p_value"], second["p_value"])

    def test_a_result_without_a_distance_matrix_is_not_tested_on_its_coordinates(self):
        counts, samples, features = _many_dimensions()
        result = dict(ordinate(counts, samples, features), distance_matrix=None)
        self.assertIsNone(permanova(result, {sample: sample[0] for sample in samples}))

    def test_the_grouped_bray_curtis_permanova_is_seeded_too(self):
        from databases.database_metrics import permanova_by_group

        counts, samples, _ = _many_dimensions(seed=5)
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "m.csv"
            header = "OTU_ID," + ",".join(samples)
            lines = [header] + [f"OTU{j + 1}," + ",".join(str(int(v)) for v in counts[:, j]) for j in range(counts.shape[1])]
            path.write_text("\n".join(lines) + "\n", encoding="utf-8")
            groups = {sample: sample[0] for sample in samples}
            first = permanova_by_group(path, groups)
            second = permanova_by_group(path, groups)
        self.assertEqual(first["seed"], PERMANOVA_SEED)
        self.assertEqual(first["p_value"], second["p_value"])


if __name__ == "__main__":
    unittest.main()
