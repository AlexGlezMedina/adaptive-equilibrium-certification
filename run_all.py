#!/usr/bin/env python3
"""Regenerate, independently audit, and summarize the manuscript experiments."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent


def run(*parts):
    command = [sys.executable, *map(str, parts)]
    print("RUN", " ".join(command[1:]), flush=True)
    subprocess.run(command, cwd=ROOT, check=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jobs", type=int, default=1,
                   help="Number of independent experimental runs to execute concurrently")
    p.add_argument("--audit-only", action="store_true",
                   help="Recheck the supplied result records without rerunning acquisition")
    args = p.parse_args()
    if args.jobs < 1:
        p.error("--jobs must be positive")
    if not args.audit_only:
        commands = []
        for name in ("henon","ikeda"):
            for alpha in (1,2,4):
                commands.append(("p1/code/run_p1.py","--benchmark",name,"--alpha",alpha))
                commands.append(("krawczyk/code/krawczyk_inherited.py","--benchmark",name,"--alpha",alpha))
        # Each job has its own acquisition register and writes distinct files.
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            list(pool.map(lambda command: run(*command), commands))
    run("p1/code/audit_p1.py")
    run("krawczyk/code/audit_inherited.py")
    run("analysis/query_efficiency.py")
    run("p1/code/validate_reference.py")
    run("p1/code/make_figures.py")
    run("-m", "unittest", "discover", "-s", "tests", "-v")
    print("All numerical records and figures regenerated or independently rechecked.")


if __name__ == "__main__":
    main()
