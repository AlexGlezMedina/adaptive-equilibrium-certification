"""Adaptive P1 interpolation and equilibrium certificates.

The benchmark equations supply measurements and regularity bounds and are used
again for post-run validation. Certificate decisions use rational arithmetic.
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction as Q
from collections import defaultdict, deque
from pathlib import Path
from typing import Callable, Iterable
import hashlib
import json
import math
import time
import sys

import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "common"))
from rational_ikeda_bound import ikeda_M_box as _ikeda_M_box

Point = tuple[Q, Q]
Triangle = tuple[Point, Point, Point]


def qceil_dyadic(x: Q, bits: int = 24) -> Q:
    """Round a nonnegative rational upward to a dyadic with 2**bits units."""
    if x < 0:
        raise ValueError("qceil_dyadic expects x >= 0")
    scale = 1 << bits
    n = (x.numerator * scale + x.denominator - 1) // x.denominator
    return Q(n, scale)


def orient(a: Point, b: Point, c: Point) -> Q:
    return (b[0]-a[0])*(c[1]-a[1]) - (b[1]-a[1])*(c[0]-a[0])


def ccw(tri: Iterable[Point]) -> Triangle:
    a, b, c = tuple(tri)
    if orient(a, b, c) < 0:
        b, c = c, b
    if orient(a, b, c) == 0:
        raise ValueError("degenerate triangle")
    return (a, b, c)


def edge_key(a: Point, b: Point) -> tuple[Point, Point]:
    return (a, b) if a < b else (b, a)


def edge_list(t: Triangle) -> list[tuple[Point, Point]]:
    return [(t[i], t[(i+1) % 3]) for i in range(3)]


def triangle_area2(t: Triangle) -> Q:
    return orient(*t)


@dataclass
class Cell:
    verts: Triangle
    level: int
    inherited_box: tuple | None = None
    parent: Triangle | None = None


class AdaptiveMesh:
    """Conforming nested red-green triangular mesh with P1 nodal hats.

    Red refinement bisects all three edges.  An unmarked neighbor is split on
    whichever of those shared edges were bisected (green refinement).  Thus
    adjacent elements have identical edge partitions and the assembled P1
    function remains continuous across every resolution interface.
    """

    def __init__(self, bounds: tuple[Q, Q, Q, Q]):
        self.bounds = bounds  # xmin, xmax, ymin, ymax
        x0, x1, y0, y1 = bounds
        p00, p10, p11, p01 = (x0,y0),(x1,y0),(x1,y1),(x0,y1)
        self.cells = [Cell(ccw((p00,p10,p11)),0), Cell(ccw((p00,p11,p01)),0)]
        self.nodes: set[Point] = {p00,p10,p11,p01}
        self.birth: dict[Point,int] = {p00:0,p10:0,p11:0,p01:0}
        self.parent_value: dict[Point, tuple[Q,Q]] = {}
        self.n_refine_calls = 0
        self.n_green_splits = 0

    def edge_map(self) -> dict[tuple[Point,Point], list[int]]:
        out=defaultdict(list)
        for i,c in enumerate(self.cells):
            for a,b in edge_list(c.verts): out[edge_key(a,b)].append(i)
        return out

    def _mid(self,a:Point,b:Point)->Point:
        return ((a[0]+b[0])/2,(a[1]+b[1])/2)

    def refine(self, marked: set[int], old_u:dict[Point,tuple[Q,Q]]) -> set[Point]:
        """Refine marked cells and conformity closure; return newly born nodes."""
        marked=set(marked)
        if not marked: return set()
        self.n_refine_calls += 1
        emap=self.edge_map()
        # Balance the mesh before refinement.  A marked cell whose edge neighbor
        # is coarser by at least one level promotes that neighbor as well.
        queue=deque(marked)
        while queue:
            i=queue.popleft(); lev=self.cells[i].level
            for a,b in edge_list(self.cells[i].verts):
                for j in emap[edge_key(a,b)]:
                    if j!=i and self.cells[j].level < lev and j not in marked:
                        marked.add(j); queue.append(j)
        split_edges=set()
        for i in marked:
            split_edges.update(edge_key(a,b) for a,b in edge_list(self.cells[i].verts))
        mids={e:self._mid(*e) for e in split_edges}
        new_nodes=set(mids.values())-self.nodes
        if not new_nodes:
            return set()
        # On each bisected edge the old P1 model is linear, hence its exact
        # value at the new midpoint is the mean of the old endpoint weights.
        for e,m in mids.items():
            self.parent_value[m]=tuple((old_u[e[0]][k]+old_u[e[1]][k])/2 for k in (0,1))
        old_cells=self.cells
        new_cells=[]
        # Determine birth levels from the finest incident parent.
        edge_parent_level={}
        for e, inds in emap.items():
            if e in split_edges:
                edge_parent_level[e]=max(old_cells[i].level for i in inds)+1
        for p in new_nodes:
            incident=[edge_parent_level[e] for e,m in mids.items() if m==p]
            self.birth[p]=max(incident)
        for i,cell in enumerate(old_cells):
            v=cell.verts
            active=[k for k in range(3) if edge_key(v[k],v[(k+1)%3]) in split_edges]
            if not active:
                new_cells.append(cell); continue
            lev=cell.level+1
            if i not in marked: self.n_green_splits += 1
            if len(active)==1:
                k=active[0]; a=v[k]; b=v[(k+1)%3]; c=v[(k+2)%3]; m=mids[edge_key(a,b)]
                children=[(a,m,c),(m,b,c)]
            elif len(active)==2:
                e1=edge_key(v[active[0]],v[(active[0]+1)%3])
                e2=edge_key(v[active[1]],v[(active[1]+1)%3])
                shared=set(e1).intersection(e2)
                if len(shared)!=1: raise AssertionError("two triangle edges must share one vertex")
                s=next(iter(shared)); a=next(p for p in e1 if p!=s); b=next(p for p in e2 if p!=s)
                ma=mids[edge_key(s,a)]; mb=mids[edge_key(s,b)]
                children=[(s,ma,mb),(ma,a,b),(ma,b,mb)]
            else:
                a,b,c=v
                mab=mids[edge_key(a,b)]; mbc=mids[edge_key(b,c)]; mca=mids[edge_key(c,a)]
                children=[(a,mab,mca),(mab,b,mbc),(mca,mbc,c),(mab,mbc,mca)]
            new_cells.extend(Cell(ccw(t),lev,cell.inherited_box,cell.verts) for t in children)
        self.cells=new_cells
        self.nodes.update(new_nodes)
        return new_nodes


@dataclass
class Benchmark:
    name: str
    bounds: tuple[Q,Q,Q,Q]
    field: Callable[[float,float], tuple[float,float]]
    kind: str


def benchmark(name: str) -> Benchmark:
    if name == "henon":
        a,b=1.4,0.3
        def g(x,y): return (1-a*x*x+y-x, b*x-y)
        return Benchmark("Hénon map (a=1.4, b=0.3)",(Q(-2),Q(2),Q(-2),Q(2)),g,"henon")
    if name == "ikeda":
        mu=0.9
        def g(x,y):
            t=0.4-6.0/(1.0+x*x+y*y)
            return (1+mu*(x*math.cos(t)-y*math.sin(t))-x,
                    mu*(x*math.sin(t)+y*math.cos(t))-y)
        return Benchmark("Ikeda map (mu=0.9)",(Q(-1,2),Q(7,2),Q(-3),Q(5)),g,"ikeda")
    raise ValueError(name)


class CurvatureOracle:
    """Cache the supplied local regularity bounds within a single run."""
    def __init__(self,b:Benchmark,regularity_factor=1):
        self.b=b; self.cache={}; self.calls=0
        self.regularity_factor=Q(regularity_factor)
        if self.regularity_factor < 1:
            raise ValueError("Regularity factor must be at least one")

    def bound(self,t:Triangle)->Q:
        key=tuple(sorted(t))
        if key in self.cache:return self.cache[key]
        xs=[p[0] for p in t]; ys=[p[1] for p in t]
        if self.b.kind=="henon":
            M=Q(14,5)
        else:
            M=_ikeda_M_box(min(xs),max(xs),min(ys),max(ys),subdiv=2)
        M *= self.regularity_factor
        self.cache[key]=M; self.calls+=1
        return M


def deterministic_noise(seed:int,p:Point)->float:
    blob=f"{seed}:{p[0]}:{p[1]}".encode()
    k=int.from_bytes(hashlib.blake2b(blob,digest_size=8).digest(),"little")
    return np.random.default_rng(k).uniform(-1.0,1.0)


class DataBook:
    def __init__(self,b:Benchmark,seed:int,noise_units:int,qbits:int=20):
        self.b=b; self.seed=seed; self.noise_units=noise_units
        self.qbits=qbits
        self.Qstep=Q(1,1<<qbits); self.eta=Q(2*noise_units+1,2*(1<<qbits))
        self.z:dict[Point,tuple[Q,Q]]={}; self.u:dict[Point,tuple[Q,Q]]={}
        self.noise:dict[Point,tuple[float,float]]={}
        self.detail:dict[Point,tuple[Q,Q]]={}
        self.birth:dict[Point,int]={}

    def acquire(self,points:Iterable[Point],birth:dict[Point,int]):
        new=[]
        for p in points:
            if p in self.z: continue
            x,y=float(p[0]),float(p[1]); g=self.b.field(x,y)
            nr=deterministic_noise(self.seed,p)
            n1=self.noise_units*float(self.Qstep)*nr
            n2=self.noise_units*float(self.Qstep)*deterministic_noise(self.seed+991,p)
            vals=[]
            for val,n in zip(g,(n1,n2)):
                zi=int(round((val+n)/float(self.Qstep)))
                vals.append(Q(zi,1<<self.qbits))
            self.z[p]=(vals[0],vals[1]); self.noise[p]=(n1,n2)
            lev=birth[p]
            self.birth[p]=lev
            # Interpolate the measured nodal value directly (c_v = z_v).
            self.u[p]=self.z[p]
            self.detail[p]=self.u[p]
            new.append(p)
        return new


def mat_inv2(A:list[list[Q]])->list[list[Q]]:
    det=A[0][0]*A[1][1]-A[0][1]*A[1][0]
    if not det:raise ValueError("degenerate triangle edge matrix")
    return [[A[1][1]/det,-A[0][1]/det],[-A[1][0]/det,A[0][0]/det]]


def cell_metrics(cell:Cell,book:DataBook,curv:CurvatureOracle):
    t=cell.verts; u=[book.u[p] for p in t]
    z=[book.z[p] for p in t]
    delta=max(book.eta + max(abs(zz[k]-uu[k]) for k in (0,1))
              for zz,uu in zip(z,u))
    xs=[p[0] for p in t];ys=[p[1] for p in t]
    hinf=max(max(xs)-min(xs),max(ys)-min(ys))
    h1=max(abs(t[i][0]-t[j][0])+abs(t[i][1]-t[j][1]) for i in range(3) for j in range(i))
    M=curv.bound(t)
    # Certified value error: nodal uncertainty plus interpolation remainder.
    pred=delta+M*hinf*h1/2
    p0=t[0]; p1=t[1]; p2=t[2]
    E=[[p1[0]-p0[0],p1[1]-p0[1]],[p2[0]-p0[0],p2[1]-p0[1]]]
    Einv=mat_inv2(E); normE=max(sum(abs(v) for v in row) for row in Einv)
    grad=[]
    for k in (0,1):
        rhs=[u[1][k]-u[0][k],u[2][k]-u[0][k]]
        grad.append(tuple(sum(Einv[i][j]*rhs[j] for j in range(2)) for i in range(2)))
    # Componentwise uncertainty in DG, obtained from the two edge differences.
    dr=normE*(M*hinf*h1+2*delta)
    local_box=tuple((grad[i][j]-dr,grad[i][j]+dr) for i in range(2) for j in range(2))
    if cell.inherited_box is None:
        box=local_box
    else:
        box=tuple((max(a[0],b[0]),min(a[1],b[1]))
                  for a,b in zip(local_box,cell.inherited_box))
        if any(lo>hi for lo,hi in box):
            raise ValueError("empty multiscale derivative intersection: check noise/curvature assumptions")
    kind=classify(box)
    recent=[p for p in t if book.birth[p]>0 and book.birth[p]>=cell.level-1]
    surplus=max((max(abs(book.detail[p][k]) for k in (0,1)) for p in recent),default=Q(0))
    return {"delta":delta,"hinf":hinf,"h1":h1,"M":M,"pred":pred,
            "grad":grad,"dr":dr,"local_box":local_box,"box":box,"kind":kind,"surplus":surplus}


def product_range(a:tuple[Q,Q],b:tuple[Q,Q])->tuple[Q,Q]:
    p=[x*y for x in a for y in b]
    return min(p),max(p)


def poly_ranges(B):
    # Factor the Jury polynomials to obtain their exact extrema on the box.
    # The result is equivalent to evaluating all 16 matrix vertices.
    a,b,c,d=B
    ad=product_range(a,d); bc=product_range(b,c)
    pplus=(ad[0]-bc[1],ad[1]-bc[0])
    pminus=product_range((a[0]+2,a[1]+2),(d[0]+2,d[1]+2))
    pminus=(pminus[0]-bc[1],pminus[1]-bc[0])
    pzero=product_range((a[0]+1,a[1]+1),(d[0]+1,d[1]+1))
    pzero=(1-pzero[1]+bc[0],1-pzero[0]+bc[1])
    return pplus,pminus,pzero


def classify(B)->str|None:
    pp,pm,p0=poly_ranges(B)
    if pp[0]>0 and pm[0]>0 and p0[0]>0:return "sink"
    if pp[0]>0 and pm[0]>0 and p0[1]<0:return "source+"
    if pp[1]<0 and pm[0]>0:return "saddle+"
    if pp[0]>0 and pm[1]<0:return "saddle-"
    return None


INDEX={"sink":1,"source+":1,"saddle+":-1,"saddle-":1}


def excluded(cell:Cell,metric,book:DataBook)->bool:
    vals=[book.u[p] for p in cell.verts]; rad=metric["pred"]
    for k in (0,1):
        comp=[v[k] for v in vals]
        if min(comp)>rad or max(comp)<-rad:return True
    return False


def segment_hits_square(a:tuple[Q,Q],b:tuple[Q,Q],r:Q)->bool:
    lo=Q(0); hi=Q(1)
    for k in (0,1):
        d=b[k]-a[k]
        if d==0:
            if not (-r<=a[k]<=r): return False
            continue
        t1=(-r-a[k])/d; t2=(r-a[k])/d
        lo=max(lo,min(t1,t2)); hi=min(hi,max(t1,t2))
        if lo>hi:return False
    return hi>=0 and lo<=1


def winding_edges(edges:list[tuple[Point,Point]],book:DataBook)->int:
    deg=0
    for p,q in edges:
        a=book.u[p];b=book.u[q]
        if a[1]<=0<b[1]:
            x=a[0]+(b[0]-a[0])*(-a[1])/(b[1]-a[1])
            if x>0:deg+=1
        elif b[1]<=0<a[1]:
            x=b[0]+(a[0]-b[0])*(-b[1])/(a[1]-b[1])
            if x>0:deg-=1
    return deg


def clusters(candidates:set[int],cells:list[Cell],emap:dict)->list[set[int]]:
    adj=defaultdict(set)
    for inds in emap.values():
        active=[i for i in inds if i in candidates]
        for i in active:
            for j in active:
                if i!=j:adj[i].add(j)
    out=[];seen=set()
    for i in sorted(candidates):
        if i in seen:continue
        comp={i};seen.add(i);q=deque([i])
        while q:
            a=q.popleft()
            for b in adj[a]:
                if b not in seen:seen.add(b);comp.add(b);q.append(b)
        out.append(comp)
    return out


def certificate(cells:list[Cell],metrics:list[dict],book:DataBook):
    emap=defaultdict(list)
    for i,c in enumerate(cells):
        for a,b in edge_list(c.verts):emap[edge_key(a,b)].append(i)
    cand={i for i,c in enumerate(cells) if not excluded(c,metrics[i],book)}
    reports=[]; unresolved=[]
    for comp in clusters(cand,cells,emap):
        boundary=[]
        for i in comp:
            for a,b in edge_list(cells[i].verts):
                if sum(j in comp for j in emap[edge_key(a,b)])==1:
                    boundary.append((a,b,i))
        safe=True
        for a,b,i in boundary:
            # Use the tighter valid bound from the cells incident on this edge.
            m=min(metrics[j]["M"] for j in emap[edge_key(a,b)])
            d=max(book.eta+abs(book.z[v][k]-book.u[v][k]) for v in (a,b) for k in (0,1))
            l_inf=max(abs(a[0]-b[0]),abs(a[1]-b[1])); l1=abs(a[0]-b[0])+abs(a[1]-b[1])
            rho=d+m*l_inf*l1/8
            if segment_hits_square(book.u[a],book.u[b],rho):safe=False;break
        deg=winding_edges([(a,b) for a,b,_ in boundary],book) if safe else None
        kinds={metrics[i]["kind"] for i in comp}
        common=next(iter(kinds)) if len(kinds)==1 and None not in kinds else None
        # Opposite signs of degree and common index indicate inconsistent bounds.
        count=None
        if deg is not None and common is not None:
            sigma=INDEX[common]
            count = deg * sigma
            if count < 0:
                raise ValueError(
                    f"Inconsistent degree and local index: degree={deg}, index={sigma}"
                )
        ok=count is not None
        if not ok:unresolved.extend(comp)
        vertices=[p for i in comp for p in cells[i].verts]
        bb=[min(float(p[0]) for p in vertices),max(float(p[0]) for p in vertices),
            min(float(p[1]) for p in vertices),max(float(p[1]) for p in vertices)]
        reports.append({"bbox":bb,"triangles":len(comp),"degree":deg,"type":common,
                        "count":count,"resolved":ok,"stable":common=="sink" and (count or 0)>0})
    return {"complete":len(unresolved)==0,"candidate_triangles":len(cand),
            "n_clusters":len(reports),"clusters":reports,"unresolved":sorted(set(unresolved)),
            "excluded_triangles":len(cells)-len(cand)}


def fit_and_measure(mesh:AdaptiveMesh,book:DataBook):
    if not book.z: book.acquire(mesh.nodes,mesh.birth)
    # Query only vertices missing from the measurement register.
    missing=mesh.nodes-set(book.z)
    if missing:book.acquire(missing,mesh.birth)


def area_and_boundary_ok(mesh:AdaptiveMesh)->dict:
    area=sum(triangle_area2(c.verts)/2 for c in mesh.cells)
    x0,x1,y0,y1=mesh.bounds
    target=(x1-x0)*(y1-y0)
    emap=mesh.edge_map()
    nonmanifold=sum(len(v)>2 for v in emap.values())
    boundary=sum(len(v)==1 for v in emap.values())
    return {"area":str(area),"target_area":str(target),"area_ok":area==target,
            "nonmanifold_edges":nonmanifold,"boundary_edges":boundary}


def run_policy(b:Benchmark,policy:str,seed:int=1,noise_units:int=0,
               pred_tol:float=.2,max_level:int=7,max_iterations:int=20,
               qbits:int=20,use_persistence:bool=True,regularity_factor=1):
    mesh=AdaptiveMesh(b.bounds); book=DataBook(b,seed,noise_units,qbits); curv=CurvatureOracle(b,regularity_factor)
    fit_and_measure(mesh,book)
    t0=time.perf_counter(); tri_visits=0; hist=[]; stopped=""
    # Preserve each cell's first data-derived enclosure for independent ancestry replay.
    provenance={}
    def record_cells(metrics):
        for cell, metric in zip(mesh.cells,metrics):
            if cell.verts not in provenance:
                provenance[cell.verts]={"vertices":cell.verts,"parent":cell.parent,
                    "M":metric["M"],"effective_box":metric["box"]}
    for it in range(max_iterations+1):
        # Current nodal P1 model and local a posteriori error/derivative boxes.
        metrics=[cell_metrics(c,book,curv) for c in mesh.cells]; tri_visits+=len(mesh.cells)
        record_cells(metrics)
        predmax=max(m["pred"] for m in metrics)
        cert=certificate(mesh.cells,metrics,book)
        err_done=predmax<=Q(str(pred_tol))
        cert_done=cert["complete"]
        hist.append({"iteration":it,"vertices":len(mesh.nodes),"triangles":len(mesh.cells),
                     "pred_bound_max":float(predmax),"cert_complete":cert_done,
                     "candidate_triangles":cert["candidate_triangles"],
                     "refinements":0})
        if policy=="error": done=err_done
        elif policy=="certificate": done=cert_done
        else: done=err_done and cert_done
        if done:
            stopped="requirements met";break
        if it==max_iterations:
            stopped="maximum level/iteration reached";break
        eligible={i for i,c in enumerate(mesh.cells) if c.level<max_level}
        if policy=="uniform": marks=eligible
        else:
            marks=set()
            if policy in ("error","joint","joint_no_persistence") and not err_done:
                marks.update(i for i in eligible if metrics[i]["pred"]>Q(str(pred_tol)))
            if policy in ("certificate","joint","joint_no_persistence") and not cert_done:
                marks.update(i for i in cert["unresolved"] if i in eligible)
        if not marks:
            stopped="no refinable cell satisfies active trigger";break
        hist[-1]["refinements"]=len(marks)
        for c,m in zip(mesh.cells,metrics): c.inherited_box=m["box"] if use_persistence else None
        new=mesh.refine(marks,book.u)
        if not new:
            stopped="mesh refinement made no new vertices";break
        book.acquire(new,mesh.birth)
        for p in new:
            book.detail[p]=tuple(book.u[p][k]-mesh.parent_value[p][k] for k in (0,1))
    elapsed=time.perf_counter()-t0
    # Recompute the final bounds and certificates for export.
    metrics=[cell_metrics(c,book,curv) for c in mesh.cells]
    record_cells(metrics)
    predmax=max(m["pred"] for m in metrics); cert=certificate(mesh.cells,metrics,book)
    val=validation_metrics(mesh,b,book)
    nroots=sum(r["count"] for r in cert["clusters"] if r["count"] is not None)
    return {"benchmark":b.name,"policy":policy,"seed":seed,"noise_units":noise_units,
            "noise_eta":float(book.eta),"pred_tol":pred_tol,"max_level":max_level,
            "regularity_factor":str(curv.regularity_factor),"use_persistence":use_persistence,
            "vertices":len(mesh.nodes),"neurons":len(mesh.nodes),"parameters":2*len(mesh.nodes),
            "triangles":len(mesh.cells),"max_level_reached":max(c.level for c in mesh.cells),
            "pred_bound_max":float(predmax),"certificate_complete":cert["complete"],
            "candidate_triangles":cert["candidate_triangles"],"certified_roots":nroots,
            "clusters":cert["clusters"],"unresolved_count":len(cert["unresolved"]),
            "uniform_rmse":val["uniform_rmse"],"uniform_p95":val["uniform_p95"],
            "uniform_max":val["uniform_max"],
            "seconds":elapsed,"triangle_visits":tri_visits,
            "curvature_interval_calls":curv.calls,
            "memory_payload_bytes_est":32*len(mesh.nodes)+24*len(mesh.cells),
            "history":hist,"stopped":stopped,"mesh":mesh,"book":book,"metrics":metrics,
            "mesh_audit":area_and_boundary_ok(mesh),"provenance":list(provenance.values())}


def validation_metrics(mesh:AdaptiveMesh,b:Benchmark,book:DataBook,n=5000)->dict:
    rng=np.random.default_rng(20261130 + book.seed + book.noise_units)
    x0,x1,y0,y1=map(float,mesh.bounds)
    pts=np.column_stack((rng.uniform(x0,x1,n),rng.uniform(y0,y1,n)))
    # Evaluate the mesh's P1 model using a public triangulation point locator.
    import matplotlib.tri as mtri
    nodes=list(mesh.nodes); ind={p:i for i,p in enumerate(nodes)}
    tri=np.array([[ind[p] for p in c.verts] for c in mesh.cells],dtype=int)
    x=np.array([float(p[0]) for p in nodes]); y=np.array([float(p[1]) for p in nodes])
    tmesh=mtri.Triangulation(x,y,tri); finder=tmesh.get_trifinder()
    tids=finder(pts[:,0],pts[:,1])
    valid=tids>=0
    U=np.array([[float(v) for v in book.u[p]] for p in nodes])
    pred=np.zeros((n,2));
    # Barycentric interpolation on selected triangles.
    for tid in np.unique(tids[valid]):
        mask=tids==tid; tv=tri[tid]; X=np.column_stack((x[tv],y[tv]))
        mat=np.vstack((X.T,np.ones(3)))
        coeff=np.linalg.solve(mat,np.vstack((pts[mask].T,np.ones(mask.sum()))))
        pred[mask]=coeff.T@U[tv]
    truth=np.array([b.field(px,py) for px,py in pts])
    errs=np.linalg.norm(pred-truth,axis=1)
    return {"uniform_rmse":float(np.sqrt(np.mean(errs**2))),
            "uniform_p95":float(np.quantile(errs,.95)),"uniform_max":float(np.max(errs))}


def export_run(result:dict,outdir:Path,tag:str):
    outdir.mkdir(parents=True,exist_ok=True)
    mesh:AdaptiveMesh=result["mesh"]; book:DataBook=result["book"]
    metrics=result["metrics"]
    # Avoid serializing non-JSON internal objects.
    clean={k:v for k,v in result.items() if k not in ("mesh","book","metrics","provenance")}
    (outdir/f"{tag}.json").write_text(json.dumps(clean,indent=2,default=str))
    (outdir/f"{tag}_ancestry.json").write_text(json.dumps(result["provenance"],default=str,separators=(",",":"))+"\n")
    import csv
    with (outdir/f"{tag}_measurements.csv").open("w",newline="") as f:
        w=csv.writer(f);w.writerow(["x","y","z1","z2","u1","u2","detail1","detail2","birth_level","noise1","noise2"])
        for p in sorted(book.z):
            w.writerow([str(p[0]),str(p[1]),str(book.z[p][0]),str(book.z[p][1]),
                        str(book.u[p][0]),str(book.u[p][1]),str(book.detail[p][0]),str(book.detail[p][1]),
                        mesh.birth[p],*book.noise[p]])
    with (outdir/f"{tag}_triangles.csv").open("w",newline="") as f:
        w=csv.writer(f);w.writerow(["triangle_id","level","x0","y0","x1","y1","x2","y2",
                                    "M_bound","pred_bound","deriv_radius","hierarchical_surplus","type","candidate",
                                    "local_box","inherited_box","effective_box"])
        for i,(c,m) in enumerate(zip(mesh.cells,metrics)):
            def box_text(box):
                return "" if box is None else ";".join(f"{lo},{hi}" for lo,hi in box)
            w.writerow([i,c.level,*[str(q) for p in c.verts for q in p],str(m["M"]),
                        str(m["pred"]),str(m["dr"]),str(m["surplus"]),m["kind"],int(not excluded(c,m,book)),
                        box_text(m["local_box"]),box_text(c.inherited_box),box_text(m["box"])])
    return clean

