#!/usr/bin/env python3
"""Independent rational/interval checker for exported 2-D certificate records.

This intentionally does not import the identification/certificate functions.
It re-evaluates observation enclosures, cell bounds, derivative boxes, candidate
components, boundary degrees, counts and classifications from CSV/JSON records.
"""
from collections import defaultdict, deque
from fractions import Fraction as Q
from pathlib import Path
from functools import lru_cache
from itertools import product as corner_product
import csv,json,math,sys

ROOT=Path(__file__).resolve().parents[1]
RES=ROOT/'results'; OUT=ROOT/'audit'
sys.path.insert(0,str(ROOT.parent/'common'))
from independent_interval_ikeda import I2 as QI, trig_box as _sin_cos_interval, hessian_bound as rational_ikeda_M
OUT.mkdir(exist_ok=True)

def qceil(x,bits=24):
    if x<0:raise ValueError
    s=1<<bits;return Q((x.numerator*s+x.denominator-1)//x.denominator,s)


def edge(a,b):return (a,b) if a<b else (b,a)
def orient(a,b,c):return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
def tri_edges(t):return [(t[i],t[(i+1)%3]) for i in range(3)]
def inv2(A):
    det=A[0][0]*A[1][1]-A[0][1]*A[1][0]
    if not det:raise ValueError('singular cell')
    return [[A[1][1]/det,-A[0][1]/det],[-A[1][0]/det,A[0][0]/det]]
def product(a,b):
    v=[x*y for x in a for y in b];return min(v),max(v)
def p_ranges(B):
    # Each Jury polynomial is affine in any one entry with the others fixed.
    # Enumerate the corners rather than use the production factorization.
    values = []
    for a, b, c, d in corner_product(*B):
        det = a*d - b*c
        tr = a + d
        values.append((det, 4 + 2*tr + det, -tr - det))
    return tuple((min(col), max(col)) for col in zip(*values))
def classify(B):
    jm,jp,j0=p_ranges(B)
    if jm[0]>0 and jp[0]>0 and j0[0]>0:return 'sink'
    if jm[0]>0 and jp[0]>0 and j0[1]<0:return 'source+'
    if jm[1]<0 and jp[0]>0:return 'saddle+'
    if jm[0]>0 and jp[1]<0:return 'saddle-'
    return None
INDEX={'sink':1,'source+':1,'saddle+':-1,'saddle-':1}

def excluded(t,u,pred):
    for k in (0,1):
        vv=[u[p][k] for p in t]
        if min(vv)>pred or max(vv)<-pred:return True
    return False

def segment_hits_square(a,b,r):
    lo=Q(0);hi=Q(1)
    for k in (0,1):
        d=b[k]-a[k]
        if d==0:
            if not -r<=a[k]<=r:return False
            continue
        t1=(-r-a[k])/d;t2=(r-a[k])/d
        lo=max(lo,min(t1,t2));hi=min(hi,max(t1,t2))
        if lo>hi:return False
    return hi>=0 and lo<=1

def winding(edges,u):
    deg=0
    for p,q in edges:
        a=u[p];b=u[q]
        if a[1]<=0<b[1]:
            x=a[0]+(b[0]-a[0])*(-a[1])/(b[1]-a[1])
            if x>0:deg+=1
        elif b[1]<=0<a[1]:
            x=b[0]+(a[0]-b[0])*(-b[1])/(a[1]-b[1])
            if x>0:deg-=1
    return deg

def interval_ikeda_G(p):
    x,y=QI(p[0]),QI(p[1]); mu=Q(9,10)
    theta=Q(2,5)-6/(1+x*x+y*y); sn,co=_sin_cos_interval(theta)
    return (1+mu*(x*co-y*sn)-x, mu*(x*sn+y*co)-y)

@lru_cache(maxsize=None)
def base_M(kind, bounds):
    """Recompute the externally declared bound using independent intervals."""
    return Q(14, 5) if kind == "henon" else rational_ikeda_M(bounds, nsub=2)


def triangle_bounds(t):
    xs, ys = zip(*t)
    return min(xs), max(xs), min(ys), max(ys)


def check_ancestry(tag, kind, alpha, z, u, eta):
    """Reconstruct every ancestor enclosure from the acquired vertex values.

    A descendant can inherit an enclosure only from an already checked
    containing triangle. This verifies validity for all compatible maps,
    not only agreement with the analytic benchmark Jacobian.
    """
    records = json.loads((RES / f"{tag}_ancestry.json").read_text())
    boxes = {}
    verified_M = {}

    def parse_triangle(raw):
        return tuple(tuple(map(Q, p)) for p in raw)

    for row in records:
        t = parse_triangle(row["vertices"])
        assert t not in boxes and orient(*t) > 0
        assert all(p in z and z[p] == u[p] for p in t)
        M = Q(row["M"])
        assert M == alpha * base_M(kind, triangle_bounds(t)), (tag, "regularity", t)
        hinf = max(max(p[j] for p in t) - min(p[j] for p in t) for j in range(2))
        h1 = max(sum(abs(a[j] - b[j]) for j in range(2)) for a in t for b in t)
        p0, p1, p2 = t
        E = [[p1[0] - p0[0], p1[1] - p0[1]],
             [p2[0] - p0[0], p2[1] - p0[1]]]
        inv = inv2(E)
        dr = max(sum(map(abs, r)) for r in inv) * (M * hinf * h1 + 2 * eta)
        local = []
        for k in range(2):
            rhs = [u[p1][k] - u[p0][k], u[p2][k] - u[p0][k]]
            for j in range(2):
                grad = sum(inv[j][l] * rhs[l] for l in range(2))
                local.append((grad - dr, grad + dr))
        if row["parent"] is not None:
            parent = parse_triangle(row["parent"])
            assert parent in boxes
            assert all(orient(a, b, p) >= 0 for a, b in tri_edges(parent) for p in t)
            assert orient(*t) < orient(*parent)
            effective = tuple((max(a[0], b[0]), min(a[1], b[1]))
                              for a, b in zip(local, boxes[parent]))
        else:
            effective = tuple(local)
        assert all(a <= b for a, b in effective)
        assert effective == tuple(tuple(map(Q, pair)) for pair in row["effective_box"])
        boxes[t] = effective
        verified_M[t] = M
    return boxes, verified_M


def check_partition(cells, z, kind):
    """Check oriented edge cancellation and exact coverage of the rectangle."""
    x0, x1, y0, y1 = ((Q(-2), Q(2), Q(-2), Q(2)) if kind == "henon"
                      else (Q(-1, 2), Q(7, 2), Q(-3), Q(5)))
    directed = defaultdict(list)
    used = set()
    area = Q(0)
    for t in cells:
        assert orient(*t) > 0
        area += orient(*t) / 2
        assert all(x0 <= x <= x1 and y0 <= y <= y1 for x, y in t)
        used.update(t)
        for a, b in tri_edges(t):
            directed[edge(a,b)].append((a,b))
    assert used == set(z), "Each distinct measurement must be a mesh vertex"
    assert area == (x1 - x0) * (y1 - y0)
    sides = [[], [], [], []]
    for items in directed.values():
        if len(items) == 2:
            a, b = items
            assert a == b[::-1], "Interior edges must cancel with opposite orientations"
            continue
        assert len(items) == 1
        a, b = items[0]
        if a[1] == b[1] == y0 and a[0] < b[0]:
            sides[0].append((a[0], b[0]))
        elif a[0] == b[0] == x1 and a[1] < b[1]:
            sides[1].append((a[1], b[1]))
        elif a[1] == b[1] == y1 and a[0] > b[0]:
            sides[2].append((b[0], a[0]))
        elif a[0] == b[0] == x0 and a[1] > b[1]:
            sides[3].append((b[1], a[1]))
        else:
            raise AssertionError(("Unpaired interior edge or invalid boundary", a, b))
    for parts, (lo, hi) in zip(sides, ((x0,x1),(y0,y1),(x0,x1),(y0,y1))):
        for a,b in sorted(parts):
            assert a == lo, "Boundary segments must cover each side without gaps"
            lo = b
        assert lo == hi
    boundary = sum(map(len,sides))
    assert len(cells) == 2*len(z) - boundary - 2
    return boundary


def truth_enclosure_ok(kind,p,z,eta):
    if kind=='henon':
        x,y=p; g=(1-Q(7,5)*x*x+y-x,Q(3,10)*x-y)
        return all(abs(z[k]-g[k])<=eta for k in range(2))
    gg=interval_ikeda_G(p)
    return all(z[k]-eta<=gg[k].lo and gg[k].hi<=z[k]+eta for k in range(2))


def run_audit(tag):
    meta=json.loads((RES/f'{tag}.json').read_text()); kind='henon' if 'henon' in tag else 'ikeda'
    E=int(meta['noise_units']);eta=Q(2*E+1,2**21)
    alpha=Q(meta['regularity_factor'])
    assert alpha>=1 and meta['use_persistence']
    with (RES/f'{tag}_measurements.csv').open() as f: mr=list(csv.DictReader(f))
    z={};u={};birth={}
    for r in mr:
        p=(Q(r['x']),Q(r['y']));assert p not in z
        z[p]=(Q(r['z1']),Q(r['z2']));u[p]=(Q(r['u1']),Q(r['u2']));birth[p]=int(r['birth_level'])
        if not truth_enclosure_ok(kind,p,z[p],eta):raise AssertionError(f'{tag}: observation enclosure fails at {p}')
    ancestor_boxes, verified_M=check_ancestry(tag,kind,alpha,z,u,eta)
    with (RES/f'{tag}_triangles.csv').open() as f: rows=list(csv.DictReader(f))
    cells=[]; metrics=[]; cand=set(); emap=defaultdict(list)
    for i,r in enumerate(rows):
        t=tuple((Q(r[f'x{k}']),Q(r[f'y{k}'])) for k in range(3));cells.append(t)
        xs=[p[0] for p in t];ys=[p[1] for p in t]
        hinf=max(max(xs)-min(xs),max(ys)-min(ys));h1=max(abs(t[a][0]-t[b][0])+abs(t[a][1]-t[b][1]) for a in range(3) for b in range(a))
        M=Q(r['M_bound']);assert M==verified_M[t]
        delta=max(eta+abs(z[p][k]-u[p][k]) for p in t for k in (0,1))
        pred=delta+M*hinf*h1/2
        if pred!=Q(r['pred_bound']):raise AssertionError(f'{tag}: prediction bound mismatch cell {i}')
        p0,p1,p2=t;E_mat=[[p1[0]-p0[0],p1[1]-p0[1]],[p2[0]-p0[0],p2[1]-p0[1]]];Einv=inv2(E_mat)
        ne=max(sum(abs(v) for v in row) for row in Einv);dr=ne*(M*hinf*h1+2*delta)
        if dr!=Q(r['deriv_radius']):raise AssertionError(f'{tag}: derivative radius mismatch cell {i}')
        grad=[]
        for k in (0,1):
            rhs=[u[p1][k]-u[p0][k],u[p2][k]-u[p0][k]]
            grad.append(tuple(sum(Einv[j][l]*rhs[l] for l in (0,1)) for j in (0,1)))
        local=tuple((grad[i][j]-dr,grad[i][j]+dr) for i in (0,1) for j in (0,1))
        def parse_box(s):
            if not s:return None
            return tuple((Q(z.split(',')[0]),Q(z.split(',')[1])) for z in s.split(';'))
        if parse_box(r['local_box'])!=local:raise AssertionError(f'{tag}: local derivative box mismatch cell {i}')
        inherited=parse_box(r['inherited_box']);effective=parse_box(r['effective_box'])
        expected=local if inherited is None else tuple((max(a[0],b[0]),min(a[1],b[1])) for a,b in zip(local,inherited))
        if any(a>b for a,b in expected):raise AssertionError(f'{tag}: empty inherited intersection cell {i}')
        if effective!=expected:raise AssertionError(f'{tag}: effective derivative box mismatch cell {i}')
        typ=classify(effective)
        if typ!=(r['type'] or None):raise AssertionError(f'{tag}: Jury type mismatch cell {i}: {typ}/{r["type"]}')
        assert effective == ancestor_boxes[t], (tag, "ancestry mismatch", i)
        ex=excluded(t,u,pred)
        if int(not ex)!=int(r['candidate']):raise AssertionError(f'{tag}: exclusion mismatch cell {i}')
        metrics.append({'M':M,'pred':pred,'type':typ,'excluded':ex})
        if not ex:cand.add(i)
        for a,b in tri_edges(t):emap[edge(a,b)].append(i)
    boundary_count=check_partition(cells,z,kind)
    assert len(z)==meta["vertices"] and len(cells)==meta["triangles"]
    assert boundary_count==meta["mesh_audit"]["boundary_edges"]
    assert float(max(m["pred"] for m in metrics))==meta["pred_bound_max"]
    # Connected candidate components, followed by exact degree/count reconstruction.
    adj=defaultdict(set)
    for ids in emap.values():
        cc=[i for i in ids if i in cand]
        for i in cc:
            for j in cc:
                if i!=j:adj[i].add(j)
    comps=[];seen=set()
    for i in sorted(cand):
        if i in seen:continue
        co={i};seen.add(i);q=deque([i])
        while q:
            a=q.popleft()
            for b in adj[a]:
                if b not in seen:seen.add(b);co.add(b);q.append(b)
        comps.append(co)
    reports=[]
    for co in comps:
        boundary=[];safe=True
        for i in co:
            t=cells[i]
            for a,b in tri_edges(t):
                if sum(j in co for j in emap[edge(a,b)])==1:
                    l_inf=max(abs(a[0]-b[0]),abs(a[1]-b[1]));l1=abs(a[0]-b[0])+abs(a[1]-b[1])
                    d=max(eta+abs(z[v][k]-u[v][k]) for v in (a,b) for k in (0,1))
                    edge_M=min(metrics[j]['M'] for j in emap[edge(a,b)])
                    rho=d+edge_M*l_inf*l1/8
                    if segment_hits_square(u[a],u[b],rho):safe=False
                    boundary.append((a,b))
        deg=winding(boundary,u) if safe else None
        kinds={metrics[i]['type'] for i in co};common=next(iter(kinds)) if len(kinds)==1 and None not in kinds else None
        count=None
        if deg is not None and common is not None:
            sigma=INDEX[common]
            count = deg * sigma
            if count < 0:
                raise AssertionError(f"{tag}: inconsistent degree {deg} and index {sigma}")
        verts=[p for i in co for p in cells[i]]
        reports.append({'bbox':[min(float(p[0]) for p in verts),max(float(p[0]) for p in verts),min(float(p[1]) for p in verts),max(float(p[1]) for p in verts)],
          'triangles':len(co),'degree':deg,'type':common,'count':count,'resolved':count is not None,
          'stable':common=='sink' and (count or 0)>0})
    if len(reports)!=len(meta['clusters']):raise AssertionError(f'{tag}: cluster count differs')
    for a,b in zip(reports,meta['clusters']):
        for key in ('triangles','degree','type','count','resolved','stable'):
            if a[key]!=b[key]:raise AssertionError(f'{tag}: cluster {key} mismatch {a[key]} != {b[key]}')
        if any(abs(x-y)>1e-12 for x,y in zip(a['bbox'],b['bbox'])):raise AssertionError(f'{tag}: cluster bbox mismatch')
    count=sum((r['count'] or 0) for r in reports if r['resolved'])
    if count!=meta['certified_roots']:raise AssertionError(f'{tag}: root count mismatch')
    if meta['certificate_complete']!=all(r['resolved'] for r in reports):raise AssertionError(f'{tag}: complete flag mismatch')
    return {'tag':tag,'benchmark':kind,'measurements':len(z),'cells_checked':len(cells),'clusters_checked':len(reports),
      'interval_observation_checks':len(z),'ancestor_cells_checked':len(ancestor_boxes),
      'boundary_vertices':boundary_count,'regularity_factor':str(alpha),
      'prediction_ok':max(m['pred'] for m in metrics)<=Q(str(meta['pred_tol'])),
      'certificate_complete':meta['certificate_complete'],'certified_roots':count,
      'exact_geometry_and_certificate_checks':True,'reported_certificates_reproduced':True}

def main():
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--tag", action="append")
    args=p.parse_args()
    tags=args.tag or [f"main_{name}_{policy}"+(f"_a{alpha}" if alpha!=1 else "")
        for name in ("henon","ikeda") for alpha in (1,2,4)
        for policy in (("error","joint") if alpha==1 else ("joint",))]
    checks=[]
    for tag in tags:
        checks.append(run_audit(tag));print(checks[-1],flush=True)
    out={'independent_checks':len(checks),'all_passed':True,
         'scope':'Independent rational reconstruction of all ancestor and final cell enclosures, exact mesh coverage, measurement compatibility, regularity bounds, exclusion, boundary degree and counts/types. Partial results are recorded without treating them as complete certificates.',
         'runs':checks}
    (OUT/('independent_audit.json' if not args.tag else f'audit_{tags[0]}.json')).write_text(json.dumps(out,indent=2))
    print('ALL PASS',len(checks))
if __name__=='__main__':main()
