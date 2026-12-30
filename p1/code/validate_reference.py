#!/usr/bin/env python3
"""Compute numerical reference roots for validation and plotting."""
import json
import sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "core"))
from adaptive_joint import benchmark


def jacobian(name, x):
    """Analytic DG, used only for the numerical reference marker."""
    a, b = x
    if name == "henon":
        return np.array([[-2.8*a-1, 1], [.3, -1]])
    den = 1 + a*a + b*b
    theta = .4 - 6/den
    c, s = np.cos(theta), np.sin(theta)
    R = np.array([[c, -s], [s, c]])
    Rp = np.array([[-s, -c], [c, -s]])
    grad_theta = 12*x/den**2
    return .9*(R + np.outer(Rp @ x, grad_theta)) - np.eye(2)


def main():
    results = {"validation_only": True}
    for name in ("henon", "ikeda"):
        meta = json.loads((ROOT / "results" / f"main_{name}_joint.json").read_text())
        field = benchmark(name).field
        refs = []
        for component in meta["clusters"]:
            if component["count"] != 1:
                continue
            x0, x1, y0, y1 = component["bbox"]
            x = np.array([(x0+x1)/2, (y0+y1)/2])
            # Start Newton iteration only after the certified component is known.
            for _ in range(30):
                g = np.array(field(*x))
                if np.linalg.norm(g, np.inf) < 1e-13:
                    break
                x -= np.linalg.solve(jacobian(name, x), g)
            assert np.linalg.norm(field(*x), np.inf) < 1e-12
            assert x0 <= x[0] <= x1 and y0 <= x[1] <= y1
            B = jacobian(name, x)
            eig = np.linalg.eigvals(np.eye(2)+B)
            refs.append({"x": float(x[0]), "y": float(x[1]),
                         "eigenvalues": [[float(z.real), float(z.imag)] for z in eig],
                         "type": component["type"], "index_sign": int(np.sign(np.linalg.det(B)))})
        results[name] = sorted(refs, key=lambda r: r["x"])
    (ROOT / "results" / "benchmark_truth_validation.json").write_text(
        json.dumps(results, indent=2) + "\n")


if __name__ == "__main__":
    main()
