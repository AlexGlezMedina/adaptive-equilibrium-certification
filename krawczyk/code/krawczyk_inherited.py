#!/usr/bin/env python3
"""Inherited-envelope Krawczyk reference with rational arithmetic."""
import argparse
from collections import deque
import csv
from fractions import Fraction as Q
import json
from pathlib import Path
import time

from setmembership_krawczyk import (
    BOUNDS, ETA, PRED_TOL, Oracle, Curvature, box_info, subdivide,
    iv, imid, iadd, isub, imul, imaxabs, mat_inv,
    interval_matrix_product, classify_jury,
)


def evaluate(X, z, J):
    """Check prediction, exclusion, inclusion and local type for one box."""
    x0, x1, y0, y1 = X
    c = ((x0+x1)/2, (y0+y1)/2)
    r = ((x1-x0)/2, (y1-y0)/2)
    Gc = [iv(v-ETA, v+ETA) for v in z]
    D = [[imid(a) for a in row] for row in J]

    # Uniform prediction radius for the affine model with slope midpoint D.
    pred = ETA + max(sum((J[i][j][1]-J[i][j][0])*r[j]/2
                         for j in range(2)) for i in range(2))
    G = []
    for i in range(2):
        v = Gc[i]
        for j in range(2):
            v = iadd(v, imul(J[i][j], iv(-r[j], r[j])))
        G.append(v)
    excluded = any(a > 0 or b < 0 for a, b in G)

    # A nonzero determinant at the interval midpoint permits preconditioning.
    C = mat_inv(D)
    K, norm, root, typ = None, None, False, None
    if C is not None and not excluded:
        CJ = interval_matrix_product(C, J)
        A = [[isub(iv(i == j), CJ[i][j]) for j in range(2)] for i in range(2)]
        norm = max(sum(imaxabs(a) for a in row) for row in A)
        K = []
        for i in range(2):
            v = iv(c[i])
            for j in range(2):
                v = isub(v, imul(iv(C[i][j]), Gc[j]))
            for j in range(2):
                v = iadd(v, imul(A[i][j], iv(-r[j], r[j])))
            K.append(v)
        # Strict inclusion plus contraction gives a unique zero for every
        # compatible map; classification uses the entire effective Jacobian box.
        root = (K[0][0] > x0 and K[0][1] < x1 and
                K[1][0] > y0 and K[1][1] < y1 and norm < 1)
        if root:
            typ = classify_jury([a for row in J for a in row])
    return pred, excluded, root, typ, K, norm


def run(name, mode, out, depth=14, regularity_factor=1):
    oracle = Oracle(name)
    curv = Curvature(name, regularity_factor)
    X0 = BOUNDS[name]
    x0, x1, y0, y1 = X0
    # The four common initial observations match the initial P1 mesh.
    for p in ((x0,y0), (x1,y0), (x1,y1), (x0,y1)):
        oracle.observe(p)
    t0 = time.perf_counter()
    queue = deque([(X0, None, None, 0)])
    records, leaves = [], []

    def closed(info):
        return ((mode == "certificate" or info[0] <= PRED_TOL)
                and (info[1] or (info[2] and info[3] is not None)))

    while queue:
        X, parent, J, d = queue.popleft()
        idx = len(records)
        c = ((X[0]+X[1])/2, (X[2]+X[3])/2)
        z = oracle.observe(c)

        # Use only the centre measurement if the inherited enclosure suffices.
        fresh, info = J is None, None
        if J is not None:
            info = evaluate(X, z, J)
            fresh = not closed(info)
        if fresh:
            Jnew = box_info(name, X, oracle, curv)["J"]
            if J is None:
                J = Jnew
            else:
                J = [[iv(max(J[i][j][0], Jnew[i][j][0]),
                         min(J[i][j][1], Jnew[i][j][1]))
                      for j in range(2)] for i in range(2)]
            info = evaluate(X, z, J)

        pred, excl, root, typ, K, norm = info
        if closed(info):
            status = "excluded" if excl else "root"
        elif d >= depth:
            status = "unresolved"
        else:
            status = "split"
        record = {
            "id": idx, "parent": parent, "depth": d, "box": [str(v) for v in X],
            "fresh": fresh, "status": status, "type": typ, "pred": str(pred),
            "J": [[[str(v) for v in a] for a in row] for row in J],
            "K": None if K is None else [[str(v) for v in a] for a in K],
            "norm": None if norm is None else str(norm),
        }
        records.append(record)
        if status == "split":
            for Y in subdivide(X):
                queue.append((Y, idx, J, d+1))
        else:
            leaves.append(record)

    roots = [r for r in leaves if r["status"] == "root"]
    unresolved = [r for r in leaves if r["status"] == "unresolved"]
    res = {
        "benchmark": name, "mode": mode,
        "regularity_factor": str(curv.regularity_factor), "max_depth": depth,
        "measurements": len(oracle.data), "boxes_visited": len(records),
        "leaf_boxes": len(leaves), "fresh_stencils": sum(r["fresh"] for r in records),
        "certified_roots": len(roots), "stable_roots": sum(r["type"]=="sink" for r in roots),
        "unresolved_boxes": len(unresolved),
        "max_pred_radius": float(max(Q(r["pred"]) for r in leaves)),
        "seconds": time.perf_counter()-t0, "root_boxes": roots,
    }

    # Store the complete tree and distinct-state ledger for independent replay.
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    suffix = "" if curv.regularity_factor == 1 else f"_a{curv.regularity_factor}"
    stem = f"{name}_{mode}{suffix}"
    (out/f"{stem}.json").write_text(json.dumps(res, indent=2)+"\n")
    (out/f"{stem}_tree.json").write_text(json.dumps(records, separators=(",",":"))+"\n")
    with (out/f"{stem}_measurements.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(("x","y","z1","z2"))
        for p, z in sorted(oracle.data.items()):
            writer.writerow([str(v) for v in (*p,*z)])
    print(stem, {k:v for k,v in res.items() if k!="root_boxes"}, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--benchmark", required=True, choices=BOUNDS)
    parser.add_argument("--mode", choices=("joint","certificate"), default="joint")
    parser.add_argument("--out", type=Path, default=Path(__file__).resolve().parents[1]/"results")
    parser.add_argument("--alpha", type=int, choices=(1,2,4), default=1)
    args = parser.parse_args()
    run(args.benchmark, args.mode, args.out, regularity_factor=args.alpha)
