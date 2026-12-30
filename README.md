# Adaptive data acquisition and equilibrium certification

Reproducibility package for the manuscript on adaptive data acquisition for the
identification of discrete maps and the certification of their equilibria.

Author: Alexander González Medina.

The package contains the experiments reported in the numerical study: the
joint P1 and inherited-envelope Krawczyk procedures for Hénon and Ikeda, the
nominal prediction-only runs, and the regularity-bound sensitivity study.
The supplied records contain the results of the original experimental protocol.
The acquisition runs can be repeated using the benchmark measurement oracles.
The reference equilibria used in the plots are computed only after acquisition.

## Requirements

- Python 3.12 (tested with the version recorded in `environment.txt`).
- NumPy 2.3.5 and Matplotlib 3.10.8.

Create an environment in the repository root and install the dependencies:

```sh
python -m venv .venv
```

Activate it with `source .venv/bin/activate` on Linux/macOS, or
`.venv\Scripts\Activate.ps1` in Windows PowerShell, then run:

```sh
python -m pip install -r requirements.txt
```

The supplied snapshot can be checked before running any experiments using
`sha256sum -c MANIFEST.sha256` (Linux or Git Bash). Do not expect the snapshot
checksums to remain unchanged after regeneration: elapsed times and some PDF
metadata vary between executions.

Run the complete numerical study, independent audits, tables, result figures
and regression tests:

```sh
python run_all.py
```

Use `python run_all.py --jobs 4` to run independent acquisitions concurrently,
or `python run_all.py --audit-only` to independently recheck the supplied
ledgers and regenerate the tables and figures without reacquiring data.
The exact-rational Ikeda runs and audits take longer than the Hénon runs.
All output paths are relative to the package root. The wall-clock times
recorded in the JSON files are machine dependent and are not a CPU benchmark.

## Experimental protocol

| Setting | Hénon | Ikeda |
|---|---|---|
| Domain | [-2,2]² | [-0.5,3.5] × [-3,5] |
| Validation seed | 7 | 11 |
| Prediction tolerance | 0.3 | 0.3 |
| Quantization step | 2⁻²⁰ | 2⁻²⁰ |
| Declared measurement error | 2⁻²¹ | 2⁻²¹ |
| Regularity factors α | 1, 2, 4 | 1, 2, 4 |
| P1 marked-cell level limit | 14 | 14 |
| Krawczyk box depth limit | 14 | 14 |

The nominal Hénon Hessian bound is 2.8. The Ikeda regularity bounds use
outward-rounded exact rational interval arithmetic on 2 × 2 subrectangles.
The factor α multiplies each nominal local bound in both methods; no noise,
tolerance, search domain or certificate criterion is changed. The P1 algorithm
also has a 16-refinement safeguard. Its initial rectangle is triangulated
along the lower-left to upper-right diagonal. Before bisection, marked cells
recursively promote coarser edge neighbours. The split pattern for two
bisected edges is fixed in `AdaptiveMesh.refine`; vertices retain their
counter-clockwise order. The vertex order sets the edge matrix used in the
derivative bound. No repeat measurements or additional
analog noise are used.

For the reference, four common corner observations are included in the initial
ledger. The comparator uses the centre of each visited box, and requests a
centred stencil only when the inherited Jacobian enclosure is insufficient.
The original reference uses natural interval evaluation of the Jury
expressions; the P1 implementation uses algebraically factored exact ranges.
This is a comparison of the complete implementations rather than an ablation
isolating one component.

## Expected results

| Map | α | P1 queries | Krawczyk queries | Reduction (%) |
|---|---:|---:|---:|---:|
| Hénon | 1 | 365 | 837 | 56.39 |
| Hénon | 2 | 1165 | 1941 | 39.98 |
| Hénon | 4 | 1240 | 3029 | 59.06 |
| Ikeda | 1 | 1608 | 4209 | 61.80 |
| Ikeda | 2 | 3227 | 7033 | 54.12 |
| Ikeda | 4 | 4828 | 11417 | 57.71 |

Every joint run satisfies the prediction bound and certifies both Hénon
equilibria (one saddle of each unstable-multiplier sign) or all three Ikeda
equilibria (two saddles and one sink). Prediction-only nominal acquisition
uses 289 and 1368 queries, respectively, without closing all equilibrium
certificates.

## Files

| Location | Purpose |
|---|---|
| `common/rational_ikeda_bound.py` | Production rational interval regularity bound |
| `common/independent_interval_ikeda.py` | Separate verifier implementation of interval bounds |
| `p1/core/adaptive_joint.py` | Nodal interpolation, mesh refinement and robust certificates |
| `p1/code/run_p1.py` | Nominal and sensitivity experiments |
| `p1/code/audit_p1.py` | Independent audit of observations, ancestry, mesh and certificates |
| `p1/code/validate_reference.py` | Post-acquisition numerical reference roots |
| `p1/code/make_figures.py` | Regenerates both numerical-result PDFs |
| `krawczyk/code/setmembership_krawczyk.py` | Reference interval arithmetic, regularity and measurement oracle |
| `krawczyk/code/krawczyk_inherited.py` | Inherited-envelope Krawczyk search |
| `krawczyk/code/audit_krawczyk.py` | Independent reference arithmetic |
| `krawczyk/code/audit_inherited.py` | Replays the complete rectangular partition and certificates |
| `analysis/query_efficiency.py` | Audited tables and nominal query accounting |
| `p1/results/`, `krawczyk/results/` | Complete distinct-state ledgers and certificate records |
| `p1/audit/independent_audit.json`, `krawczyk/results/audit.json` | Verification reports |
| `analysis/results/` | Tabulated numerical study values |
| `figures/adaptive_meshes.pdf`, `figures/equilibrium_details.pdf` | Numerical result figures, English labels |
| `figures/predictive_ambiguity.pdf`, `figures/admissible_resolution_en.pdf` | Theoretical illustrations from the manuscript (static PDFs) |
| `figures/adaptive_strategy_flowchart.pdf`, `figures/make_adaptive_strategy_flowchart.py` | Algorithm flowchart and its Matplotlib source |
| `tests/` | Degree/index consistency tests and checks against the reported numerical values |

The P1 ancestry records preserve each newly created triangle, its parent,
its declared regularity bound and its effective Jacobian enclosure.
The separate verifier reconstructs ancestor bounds from recorded measurements,
checks containment, verifies exact oriented mesh-edge cancellation and
coverage, and evaluates the Jury polynomials at all 16 interval-matrix
corners rather than using the production factorization. The Krawczyk auditor reconstructs the stencils, inherited intervals,
partition, inclusion and contraction tests from the full rectangular tree.
The audits validate the reported computational certificates under the
declared assumptions; they do not infer valid regularity bounds for an
arbitrary unknown physical system.

The archive does not include unused historical uniform-grid, certificate-only,
or no-persistence output files. The common interval utilities are shared
between the experimental methods, but the independent verifier does not
import the production certificate routines.

## Additional checks

Run the regression tests and check the reported numerical values with:

```sh
python -m unittest discover -s tests -v
```

A negative degree-to-index count is treated as an inconsistency, not as a
request for further refinement. The run raises an exception and does not
report a successful certificate. These tests also distinguish an
unclassified component from an inconsistent one.

The flowchart can be regenerated separately:

```sh
python figures/make_adaptive_strategy_flowchart.py
```

The two theoretical illustration PDFs are supplied as manuscript assets; their
original plotting scripts are not included. The analytical examples and
parameter values are specified in the manuscript. The two result figures are
regenerated by `run_all.py` and use the nominal acquisition records.

## Citation

Please cite the associated manuscript and this package when using the code or
results. Bibliographic metadata for the package is provided in `CITATION.cff`.
