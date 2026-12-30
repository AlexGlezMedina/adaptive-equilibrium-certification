"""Regression tests for the degree/index consistency check."""
import sys
import unittest
from fractions import Fraction as Q
from pathlib import Path
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "p1" / "core"))
from adaptive_joint import Cell, certificate


class DegreeConsistencyTest(unittest.TestCase):
    def setUp(self):
        vertices = ((Q(-1), Q(-1)), (Q(1), Q(-1)), (Q(0), Q(1)))
        self.cells = [Cell(vertices, 0)]
        self.book = SimpleNamespace(
            eta=Q(0), z=dict(zip(vertices, vertices)), u=dict(zip(vertices, vertices))
        )

    def test_positive_degree_and_positive_index(self):
        result = certificate(self.cells, [{"M": Q(0), "pred": Q(0), "kind": "sink"}], self.book)
        self.assertTrue(result["complete"])
        self.assertEqual(result["clusters"][0]["count"], 1)

    def test_positive_degree_and_negative_index(self):
        # Deliberately inconsistent metadata: the identity field has degree +1.
        with self.assertRaisesRegex(ValueError, "Inconsistent degree and local index"):
            certificate(self.cells, [{"M": Q(0), "pred": Q(0), "kind": "saddle+"}], self.book)

    def test_unclassified_component_is_not_an_inconsistency(self):
        result = certificate(self.cells, [{"M": Q(0), "pred": Q(0), "kind": None}], self.book)
        self.assertFalse(result["complete"])
        self.assertEqual(result["unresolved"], [0])


if __name__ == "__main__":
    unittest.main()
