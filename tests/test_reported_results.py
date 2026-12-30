"""Check the numerical values reported in the manuscript against the output tables."""
import csv
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def load_json(path):
    return json.loads((ROOT / path).read_text())


class ReportedResultsTest(unittest.TestCase):
    def test_joint_runs(self):
        # Query counts, reported radii (six decimal places), and types of all roots.
        expected = {
            ("henon", 1): (365, 837, "0.175000", "0.175409", "56.4"),
            ("henon", 2): (1165, 1941, "0.087500", "0.175578", "40.0"),
            ("henon", 4): (1240, 3029, "0.175000", "0.175409", "59.1"),
            ("ikeda", 1): (1608, 4209, "0.299631", "0.298859", "61.8"),
            ("ikeda", 2): (3227, 7033, "0.299661", "0.299719", "54.1"),
            ("ikeda", 4): (4828, 11417, "0.299702", "0.299971", "57.7"),
        }
        with (ROOT / "analysis/results/regularity_sensitivity.csv").open() as stream:
            rows = list(csv.DictReader(stream))
        self.assertEqual(len(rows), len(expected))
        for row in rows:
            key = row["benchmark"], int(row["alpha"])
            with self.subTest(run=key):
                actual = (int(row["p1_queries"]), int(row["krawczyk_queries"]),
                          f'{float(row["p1_pred_bound"]):.6f}',
                          f'{float(row["krawczyk_pred_bound"]):.6f}',
                          f'{float(row["reduction_percent"]):.1f}')
                self.assertEqual(actual, expected[key])
                self.assertEqual(row["p1_success"], "True")
                self.assertEqual(row["krawczyk_success"], "True")
                count = 2 if key[0] == "henon" else 3
                self.assertEqual(int(row["p1_roots"]), count)
                self.assertEqual(int(row["krawczyk_roots"]), count)

    def test_nominal_prediction_and_query_accounting(self):
        expected = {
            "henon": (289, "0.175000", "0.01567", (365, 664, 64), (401, 108, 837)),
            "ikeda": (1368, "0.299631", "0.00611", (1608, 3117, 97), (1389, 704, 4209)),
        }
        report = load_json("analysis/results/query_efficiency.json")
        for name, (queries, radius, rmse, mesh, reference) in expected.items():
            with self.subTest(benchmark=name):
                pred = load_json(f"p1/results/main_{name}_error.json")
                joint = load_json(f"p1/results/main_{name}_joint.json")
                self.assertEqual(pred["vertices"], queries)
                self.assertEqual(f'{pred["pred_bound_max"]:.6f}', radius)
                self.assertFalse(pred["certificate_complete"])
                self.assertEqual(f'{joint["uniform_rmse"]:.5f}', rmse)
                m = report["mesh_accounting"][name]
                self.assertEqual((m["vertices"], m["triangles"], m["boundary"]), mesh)
                k = report["nominal_reference"][name]
                self.assertEqual((k["centres"], k["fresh_stencils"], k["distinct_queries"]),
                                 reference)

    def test_nominal_reference_roots(self):
        roots = load_json("p1/results/benchmark_truth_validation.json")
        expected = {
            "henon": [(-1.13135, -0.33941, "saddle+"), (0.63135, 0.18941, "saddle-")],
            "ikeda": [(0.53275, 0.24690, "saddle-"), (1.11427, -2.28569, "saddle+"),
                      (2.97213, 4.14595, "sink")],
        }
        for name, values in expected.items():
            actual = [(round(r["x"], 5), round(r["y"], 5), r["type"]) for r in roots[name]]
            self.assertEqual(actual, values)
        meta = load_json("p1/results/main_ikeda_joint.json")
        zero = [c for c in meta["clusters"] if c["count"] == 0]
        self.assertEqual(len(zero), 1)
        self.assertEqual(zero[0]["degree"], 0)
        self.assertEqual(zero[0]["type"], "saddle-")


if __name__ == "__main__":
    unittest.main()
