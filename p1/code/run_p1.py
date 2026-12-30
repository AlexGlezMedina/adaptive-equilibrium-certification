#!/usr/bin/env python3
"""Generate the prediction-only and joint acquisition experiments."""
import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "core"))
from adaptive_joint import benchmark, export_run, run_policy

OUT = ROOT / "results"
CONFIG = {"henon": 7, "ikeda": 11}
MAX_LEVEL = 14


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--benchmark", choices=CONFIG)
    parser.add_argument("--alpha", type=int, choices=(1, 2, 4))
    args = parser.parse_args()
    for name, seed in CONFIG.items():
        if args.benchmark and args.benchmark != name:
            continue
        for alpha in (1, 2, 4):
            if args.alpha and args.alpha != alpha:
                continue
            # Run the prediction-only control at the nominal regularity bound.
            for policy in (("error", "joint") if alpha == 1 else ("joint",)):
                tag = f"main_{name}_{policy}" + (f"_a{alpha}" if alpha != 1 else "")
                result = run_policy(
                    benchmark(name), policy, seed=seed, noise_units=0,
                    pred_tol=0.3, max_level=MAX_LEVEL,
                    max_iterations=MAX_LEVEL + 2, use_persistence=True,
                    regularity_factor=alpha,
                )
                export_run(result, OUT, tag)
                print(tag, result["vertices"], result["pred_bound_max"],
                      result["certified_roots"], result["stopped"], flush=True)


if __name__ == "__main__":
    main()
