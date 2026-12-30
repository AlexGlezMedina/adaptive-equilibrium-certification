#!/usr/bin/env python3
"""Build the numerical tables directly from the independently audited records."""
import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
P1 = ROOT / "p1" / "results"
KRAW = ROOT / "krawczyk" / "results"
OUT = ROOT / "analysis" / "results"


def read_json(path):
    return json.loads(path.read_text())


def main():
    # An audit pass verifies the records, not necessarily a successful certificate.
    p_audit = read_json(ROOT / "p1" / "audit" / "independent_audit.json")
    k_audit = read_json(KRAW / "audit.json")
    assert p_audit["all_passed"] and k_audit["all_pass"]
    pa = {entry["tag"]: entry for entry in p_audit["runs"]}
    ka = {entry["run"]: entry for entry in k_audit["runs"]}
    rows = []
    prediction_only = []
    mesh_accounting = {}
    nominal_accounting = {}
    for name in ("henon", "ikeda"):
        pred = read_json(P1 / f"main_{name}_error.json")
        pred_audit = pa[f"main_{name}_error"]
        assert pred_audit["prediction_ok"]
        prediction_only.append({
            "benchmark": name,
            "queries": pred["vertices"],
            "pred_bound": pred["pred_bound_max"],
            "certificate_complete": pred["certificate_complete"],
            "rmse_euclidean": pred["uniform_rmse"],
        })
        for alpha in (1, 2, 4):
            suffix = "" if alpha == 1 else f"_a{alpha}"
            ptag, ktag = f"main_{name}_joint{suffix}", f"{name}_joint{suffix}"
            p = read_json(P1 / f"{ptag}.json")
            k = read_json(KRAW / f"{ktag}.json")
            assert pa[ptag]["regularity_factor"] == ka[ktag]["regularity_factor"] == str(alpha)
            p_ok = pa[ptag]["certificate_complete"] and pa[ptag]["prediction_ok"]
            k_ok = ka[ktag]["complete"] and ka[ktag]["prediction_ok"]
            # Only compare completed tasks; an early abstention is not a saving.
            reduction = 100 * (1 - p["vertices"] / k["measurements"]) if p_ok and k_ok else None
            types_p = sorted(c["type"] for c in p["clusters"]
                             if c["count"] is not None for _ in range(c["count"]))
            types_k = sorted(ka[ktag]["root_types"])
            translated = {"saddle+": "saddle_positive", "saddle-": "saddle_negative",
                          "source+": "source", "sink": "sink"}
            if p_ok and k_ok:
                assert sorted(translated[t] for t in types_p) == types_k
            rows.append({
                "benchmark": name, "alpha": alpha,
                "p1_queries": p["vertices"], "krawczyk_queries": k["measurements"],
                "p1_pred_bound": p["pred_bound_max"], "krawczyk_pred_bound": k["max_pred_radius"],
                "p1_success": p_ok, "krawczyk_success": k_ok,
                "p1_roots": p["certified_roots"], "krawczyk_roots": k["certified_roots"],
                "p1_types": ";".join(types_p), "krawczyk_types": ";".join(types_k),
                "reduction_percent": reduction, "p1_rmse_euclidean": p["uniform_rmse"],
                "p1_max_level": p["max_level_reached"],
                "p1_elapsed_seconds": p["seconds"], "krawczyk_elapsed_seconds": k["seconds"],
            })
            if alpha == 1:
                v, t, b = p["vertices"], p["triangles"], pa[ptag]["boundary_vertices"]
                assert t == 2*v-b-2
                mesh_accounting[name] = {"vertices": v, "triangles": t, "boundary": b,
                                         "incidences_per_vertex": 3*t/v}
                centres, fresh = k["boxes_visited"], k["fresh_stencils"]
                assert centres + 4*fresh + 4 == k["measurements"]
                nominal_accounting[name] = {"centres": centres, "fresh_stencils": fresh,
                                             "stencil_queries": 4*fresh, "initial_corners": 4,
                                             "distinct_queries": k["measurements"]}
    OUT.mkdir(exist_ok=True)
    for filename, table in (("regularity_sensitivity.csv", rows),
                            ("prediction_only.csv", prediction_only)):
        with (OUT / filename).open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(table[0]))
            writer.writeheader()
            writer.writerows(table)
    (OUT / "query_efficiency.json").write_text(json.dumps({
        "mesh_accounting": mesh_accounting, "nominal_reference": nominal_accounting,
        "sensitivity": rows, "prediction_only": prediction_only,
    }, indent=2) + "\n")
    for row in rows:
        print(row["benchmark"], row["alpha"], row["p1_queries"],
              row["krawczyk_queries"], row["reduction_percent"])


if __name__ == "__main__":
    main()
