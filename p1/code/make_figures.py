#!/usr/bin/env python3
"""Regenerate the two manuscript figures from the nominal audited mesh records."""
from collections import defaultdict, deque
from fractions import Fraction as Q
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.patches import Patch, Polygon
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
FIGURES = ROOT.parent / "figures"
plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 10,
                     "pdf.fonttype": 42, "ps.fonttype": 42})


def load_mesh(name):
    tag = f"main_{name}_joint"
    meta = json.loads((RESULTS / f"{tag}.json").read_text())
    with (RESULTS / f"{tag}_triangles.csv").open() as f:
        rows = list(csv.DictReader(f))
    # Exact rational vertices are used for edge adjacency; floats are only for plotting.
    cells = [tuple((Q(r[f"x{k}"]), Q(r[f"y{k}"])) for k in range(3)) for r in rows]
    vertices = np.asarray(cells, dtype=float)
    levels = np.array([int(r["level"]) for r in rows])
    cand = {i for i, r in enumerate(rows) if int(r["candidate"])}
    edges = defaultdict(list)
    for i in cand:
        t = cells[i]
        for k in range(3):
            edges[tuple(sorted((t[k], t[(k+1) % 3])))].append(i)
    neighbours = defaultdict(set)
    for group in edges.values():
        for i in group:
            neighbours[i].update(set(group)-{i})
    components, seen = [], set()
    for i in sorted(cand):
        if i in seen:
            continue
        comp, queue = {i}, deque([i])
        seen.add(i)
        while queue:
            for j in neighbours[queue.popleft()] - seen:
                seen.add(j)
                comp.add(j)
                queue.append(j)
        idx = sorted(comp)
        bounds = vertices[idx].reshape(-1, 2)
        bbox = [bounds[:,0].min(), bounds[:,0].max(), bounds[:,1].min(), bounds[:,1].max()]
        info = meta["clusters"][len(components)]
        assert np.allclose(bbox, info["bbox"], rtol=0, atol=1e-12)
        assert info["triangles"] == len(idx)
        components.append((idx, info))
    assert len(components)==len(meta["clusters"])
    return meta, vertices, levels, components


def add_mesh(ax, vertices, **kwargs):
    ax.add_collection(PolyCollection(vertices, **kwargs))
    ax.autoscale_view()
    ax.set_aspect("equal")


def main():
    FIGURES.mkdir(exist_ok=True)
    truth = json.loads((RESULTS / "benchmark_truth_validation.json").read_text())
    data = {name: load_mesh(name) for name in ("henon", "ikeda")}
    max_level = max(v[2].max() for v in data.values())
    norm = plt.Normalize(0, max_level)
    cmap = plt.get_cmap("viridis")
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 4.0), layout="constrained",
                             gridspec_kw={"width_ratios": [1, .92]})
    for ax, name, title, prefix in zip(axes, ("henon","ikeda"), ("Hénon","Ikeda"), ("H","I")):
        meta, verts, levels, comps = data[name]
        add_mesh(ax, verts, facecolors=cmap(norm(levels)), edgecolors="#34343a",
                 linewidths=.18)
        ax.set_title(f"{title} ({meta['vertices']} queries)")
        ax.set_xlabel(r"$x_1$")
        ax.set_ylabel(r"$x_2$")
        ax.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=5))
        ax.yaxis.set_major_locator(MaxNLocator(integer=True, nbins=6))
        for i, r in enumerate(truth[name], 1):
            pt = (r["x"], r["y"])
            ax.plot(*pt, "o", ms=5, mfc="white", mec="#9b2b14", mew=1.1, zorder=3)
            ax.annotate(f"{prefix}{i}", pt, xytext=(5, 7), textcoords="offset points",
                        color="black", fontsize=9, weight="bold",
                        bbox={"fc":"white","ec":"none","alpha":.87,"pad":1.5})
    bar = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), ax=axes,
                       shrink=.8, pad=.03, ticks=range(0, max_level+1, 2))
    bar.set_label("Refinement level")
    fig.savefig(FIGURES / "adaptive_meshes.pdf")
    plt.close(fig)

    # Plot local coordinates relative to each reference root.
    specs = [("henon",0,"H1: saddle",.01,.01),
             ("henon",1,"H2: saddle",.01,.01),
             ("ikeda",0,"I1: saddle",.001,.001),
             ("ikeda",1,"I2: saddle",.01,.01),
             ("ikeda",2,"I3: sink",.01,.1)]
    fig = plt.figure(figsize=(7.2, 5.2), layout="constrained")
    grid = fig.add_gridspec(2, 6)
    panels = [fig.add_subplot(grid[0,0:3]), fig.add_subplot(grid[0,3:6]),
              fig.add_subplot(grid[1,0:2]), fig.add_subplot(grid[1,2:4]),
              fig.add_subplot(grid[1,4:6])]
    for ax, (name,i,title,sx,sy) in zip(panels, specs):
        root = truth[name][i]
        ref = np.array([root["x"],root["y"]])
        _, verts, _, comps = data[name]
        one = next((idx for idx,info in comps if info["count"]==1 and
                    info["bbox"][0]<=ref[0]<=info["bbox"][1] and
                    info["bbox"][2]<=ref[1]<=info["bbox"][3]))
        scale = np.array([sx,sy])
        local = (verts-ref)/scale
        selected = list(one)
        zero = []
        if name=="ikeda" and i==0:
            zero = [j for idx,info in comps if info["count"]==0 for j in idx]
            selected += zero
        pts = local[selected].reshape(-1,2)
        lo, hi = pts.min(axis=0), pts.max(axis=0)
        margin = .30*np.maximum(hi-lo, .5)
        lo,hi = lo-margin,hi+margin
        mask = np.all(local.max(axis=1)>=lo,axis=1) & np.all(local.min(axis=1)<=hi,axis=1)
        add_mesh(ax, local[mask], facecolors="#f0f1f2",edgecolors="#879098",linewidths=.45)
        for idx in one:
            ax.add_patch(Polygon(local[idx],fc="#f5cd65",ec="#9b791d",lw=.7,zorder=2))
        for idx in zero:
            ax.add_patch(Polygon(local[idx],fc="white",ec="#575757",hatch="////",lw=.7,zorder=3))
        ax.plot(0,0,"o",ms=5,mfc="white",mec="#9b2b14",mew=1.1,zorder=4)
        ax.set(xlim=(lo[0],hi[0]),ylim=(lo[1],hi[1]),title=title,
               xlabel=rf"$(x_1-x_1^*)/10^{{{int(np.log10(sx))}}}$",
               ylabel=rf"$(x_2-x_2^*)/10^{{{int(np.log10(sy))}}}$")
        ax.set_aspect("auto")
        ax.set_box_aspect(1)
        ax.xaxis.set_major_locator(MaxNLocator(3))
        ax.yaxis.set_major_locator(MaxNLocator(3))
    fig.legend(handles=[Patch(fc="#f5cd65",ec="#9b791d",label="Count one"),
                        Patch(fc="white",ec="#575757",hatch="////",label="Count zero"),
                        Line2D([],[],marker="o",mfc="white",mec="#9b2b14",
                               ls="",label="Reference root")],
               loc="outside lower center",ncol=3,frameon=False,fontsize=9)
    fig.savefig(FIGURES / "equilibrium_details.pdf")
    plt.close(fig)


if __name__=="__main__":
    main()
