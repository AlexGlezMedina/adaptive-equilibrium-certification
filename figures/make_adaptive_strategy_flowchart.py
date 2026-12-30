"""Generate the vector flowchart of the adaptive acquisition procedure.

Run with Python and Matplotlib:
    python figures/make_adaptive_strategy_flowchart.py
"""
from pathlib import Path
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Polygon, FancyArrowPatch

# Dimensions and coordinates are expressed in typographic points.
WIDTH, HEIGHT = 490, 454
OUT = Path(__file__).resolve().parent
mpl.rcParams.update({
    "font.family": "DejaVu Sans",
    "mathtext.fontset": "dejavusans",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "text.color": "#182b36",
    "savefig.facecolor": "white",
})

fig = plt.figure(figsize=(WIDTH / 72, HEIGHT / 72), facecolor="white")
ax = fig.add_axes([0, 0, 1, 1])
ax.set(xlim=(0, WIDTH), ylim=(0, HEIGHT))
ax.set_aspect("equal")
ax.axis("off")

INK = "#314a57"
SHARED = "#e9f0f3"
PRED = "#edf4fa"
CERT = "#ebf4f0"
PRED_INK = "#345e82"
CERT_INK = "#326b57"
SUCCESS = "#e8f3eb"
ABSTAIN = "#fff3e5"
AMBER = "#92632e"

# Blocks are specified by their central position and dimensions.
def box(x, y, w, h, fill, edge=INK, radius=3):
    ax.add_patch(FancyBboxPatch(
        (x-w/2, y-h/2), w, h,
        boxstyle=f"round,pad=0,rounding_size={radius}",
        facecolor=fill, edgecolor=edge, linewidth=1.05, zorder=3
    ))


def label(x, y, s, size=10.4, weight="normal", color=None, **kwargs):
    ax.text(x, y, s, ha="center", va="center", fontsize=size,
            fontweight=weight, color=color or "#182b36", zorder=4,
            **kwargs)


def diamond(x, y, w, h, s):
    ax.add_patch(Polygon(
        [(x, y+h/2), (x+w/2, y), (x, y-h/2), (x-w/2, y)],
        closed=True, facecolor="white", edgecolor=INK,
        linewidth=1.1, zorder=3
    ))
    label(x, y, s, size=10.3, weight="medium", linespacing=1.15)


def route(points, *, color=INK, arrow=True, lw=1.15):
    # Orthogonal connectors, with an arrowhead only on the final segment.
    if len(points) > 2:
        x, y = zip(*points[:-1])
        ax.plot(x, y, color=color, linewidth=lw,
                solid_joinstyle="round", solid_capstyle="round", zorder=1)
    start, end = points[-2], points[-1]
    if arrow:
        ax.add_patch(FancyArrowPatch(
            start, end, arrowstyle="-|>", mutation_scale=8.3,
            shrinkA=0, shrinkB=0, linewidth=lw, color=color, zorder=2
        ))
    else:
        ax.plot([start[0], end[0]], [start[1], end[1]],
                color=color, linewidth=lw, zorder=1)


# Shared acquisition and representation.
X = 236
box(X, 428, 320, 37, "white")
label(X, 434, r"Initial mesh $\mathcal{T}_0$ and tolerance $\varepsilon_{\mathrm{pred}}$",
      10.7, "semibold")
label(X, 420, "Valid regularity and measurement-error bounds", 10.2)

box(X, 379, 320, 38, SHARED)
label(X, 386, "Query unmeasured vertices", 11.1, "semibold")
label(X, 371, r"Update shared nodal data $(v,z_v,\eta_v)$", 10.5)

box(X, 323, 320, 51, SHARED)
label(X, 337, r"Build the continuous $P_1$ predictor", 11.1, "semibold")
label(X, 322, r"Compute error bounds $\rho_T$ and Jacobian enclosures", 10.4)
label(X, 308, "Intersect with inherited Jacobian enclosures", 10.4)

route([(X, 409.5), (X, 398)])
route([(X, 360), (X, 348.5)])

# Both tasks operate on the same mesh, bounds and measurement record.
PX, EX = 112, 350
box(PX, 235, 202, 94, PRED, PRED_INK)
label(PX, 268, "Prediction", 11.4, "semibold", PRED_INK)
label(PX, 248, "Check each local error bound", 10.5)
label(PX, 233, r"$\rho_T > \varepsilon_{\mathrm{pred}}$?", 11.1)
label(PX, 215, "Mark triangles exceeding", 10.4, "medium")
label(PX, 202, "the tolerance", 10.4, "medium")

box(EX, 235, 244, 94, CERT, CERT_INK)
label(EX, 268, "Equilibrium certification", 11.4, "semibold", CERT_INK)
label(EX, 249, "Exclude cells; group remaining candidates", 10.0)
label(EX, 235, "Certify zero-free boundaries; compute degree", 10.0)
label(EX, 221, "Check common Jury type; certify counts", 10.0)
label(EX, 205, "Mark all cells of unresolved components", 10.0, "medium")

route([(X, 297.5), (X, 289), (PX, 289), (PX, 282)])
route([(X, 289), (EX, 289), (EX, 282)])

# Union of the two marked sets, as in the manuscript's marking rule.
box(X, 163, 250, 28, SHARED)
label(X, 163, r"Joint marking: union of both sets ($\mathcal{M}_m$)", 10.5, "semibold")
route([(PX, 188), (PX, 183), (X, 183), (X, 177)])
route([(EX, 188), (EX, 183), (X, 183)], arrow=False)

# Stopping and refinement decisions.
diamond(X, 112, 116, 44, r"$\mathcal{M}_m=\varnothing$?")
route([(X, 149), (X, 134)])
box(78, 112, 137, 43, SUCCESS, CERT_INK, radius=6)
label(78, 125, "Success", 11.1, "semibold", CERT_INK)
label(78, 111, "Certified predictor", 10.2)
label(78, 98, "Counts and types", 10.2)
route([(178, 112), (146.5, 112)], color=CERT_INK)
label(162, 121, "Yes", 9.4, color=CERT_INK)

diamond(X, 52, 118, 48, "Refinement\npossible?")
route([(X, 90), (X, 76)])
label(249, 84, "No", 9.4)
box(78, 52, 137, 35, ABSTAIN, AMBER, radius=6)
label(78, 59, "Abstention", 11, "semibold", AMBER)
label(78, 45, "Unresolved requirements", 9.9)
route([(177, 52), (146.5, 52)], color=AMBER)
label(162, 61, "No", 9.4, color=AMBER)

box(397, 52, 154, 46, SHARED)
label(397, 65, "Conforming refinement", 10.6, "semibold")
label(397, 51, r"Update mesh to $\mathcal{T}_{m+1}$", 10.1)
label(397, 38, "Retain existing data", 10.1)
route([(295, 52), (320, 52)])
label(307.5, 63, "Yes", 9.3)
route([(474, 52), (482, 52), (482, 379), (396, 379)])
# The loop retains old observations; only the next unmeasured vertices
# are queried. Inconsistency is a global fail-fast guard.
label(245, 10, "Any detected inconsistency leads to immediate abstention.",
      10.0, color=AMBER)

pdf_path = OUT / "adaptive_strategy_flowchart.pdf"
fig.savefig(pdf_path, format="pdf", metadata={
    "Title": "Adaptive acquisition for prediction and equilibrium certification",
    "Subject": "Algorithm flowchart",
})
plt.close(fig)
