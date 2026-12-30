#!/usr/bin/env python3
"""Set-membership interval envelopes and robust Krawczyk certification.

A fresh Jacobian enclosure uses one center observation and centered
differences in the two coordinate directions. The inherited-envelope search
can reuse an existing enclosure instead. Interval decisions use Fraction;
benchmark values are quantized by the measurement oracle.
"""
from __future__ import annotations
from collections import deque
from fractions import Fraction as Q
from pathlib import Path
import argparse, csv, json, math, sys, time

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "common"))
from rational_ikeda_bound import ikeda_M_box

ETA = Q(1, 1 << 21)
QSTEP = 1 << 20
PRED_TOL = Q(3, 10)

def qceil(a: Q, bits: int = 24) -> Q:
    s=1<<bits
    return Q((a.numerator*s+a.denominator-1)//a.denominator,s)

def optimal_centered_step(M: Q, available: Q, bits: int = 20) -> Q:
    """Dyadic h minimizing M*h/2 + eta/h, clipped to the box radius."""
    if M<=0: return available
    s=1<<bits; target=2*ETA/M
    n=math.isqrt((target.numerator*s*s)//target.denominator)
    cand={max(1,n),max(1,n+1)}
    hs=[min(available,Q(k,s)) for k in cand]
    return min(hs,key=lambda h:M*h/2+ETA/h)

def iv(a,b=None):
    a=Q(a); b=a if b is None else Q(b)
    if a>b: raise ValueError("reversed interval")
    return (a,b)
def iadd(a,b): return (a[0]+b[0],a[1]+b[1])
def ineg(a): return (-a[1],-a[0])
def isub(a,b): return iadd(a,ineg(b))
def imul(a,b):
    p=(a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]); return (min(p),max(p))
def imid(a): return (a[0]+a[1])/2
def imaxabs(a): return max(abs(a[0]),abs(a[1]))
def mat_inv(A):
    d=A[0][0]*A[1][1]-A[0][1]*A[1][0]
    if d==0: return None
    return [[A[1][1]/d,-A[0][1]/d],[-A[1][0]/d,A[0][0]/d]]
def interval_matrix_product(A,B):
    C=[]
    for i in range(2):
        row=[]
        for j in range(2):
            v=iv(0)
            for k in range(2): v=iadd(v,imul(iv(A[i][k]),B[k][j]))
            row.append(v)
        C.append(row)
    return C

def product_range(a,b): return imul(a,b)
def jury_ranges(B):
    # Natural interval evaluation; this is the original reference implementation.
    # Repeated matrix entries can make these bounds wider than exact extrema.
    a,b,c,d=B
    ad=imul(a,d); bc=imul(b,c)
    det=isub(ad,bc)
    tr=iadd(a,d)
    j0=ineg(iadd(tr,det))
    jm=det
    jp=iadd(iv(4),iadd(imul(iv(2),tr),det))
    return j0,jm,jp
def classify_jury(B):
    """Robust classification of A=I+B using interval Jury quantities.

    j0=1-det(A), jm=1-tr(A)+det(A), jp=1+tr(A)+det(A).
    Jury gives a sink if all three are positive; opposite signs of jm,jp
    place exactly one real multiplier in (-1,1), certifying a saddle. Applying
    Jury to the reciprocal map gives a source if j0*jm and j0*jp are both
    strictly negative. Otherwise classification abstains.
    """
    j0,jm,jp=jury_ranges(B)
    if j0[0]>0 and jm[0]>0 and jp[0]>0: return "sink"
    if (jm[0]>0 and jp[1]<0) or (jm[1]<0 and jp[0]>0): return "saddle"
    p0=imul(j0,jm); p1=imul(j0,jp)
    if p0[1]<0 and p1[1]<0: return "source"
    return None

def bench(name,x,y):
    if name=="henon":
        return (1-1.4*x*x+y-x, .3*x-y)
    if name=="ikeda":
        t=.4-6/(1+x*x+y*y); mu=.9
        return (1+mu*(x*math.cos(t)-y*math.sin(t))-x,
                mu*(x*math.sin(t)+y*math.cos(t))-y)
    raise ValueError(name)

BOUNDS={"henon":(Q(-2),Q(2),Q(-2),Q(2)),
        "ikeda":(Q(-1,2),Q(7,2),Q(-3),Q(5))}

class Oracle:
    def __init__(self,name): self.name=name; self.data={}; self.calls=0
    def observe(self,p):
        if p not in self.data:
            g=bench(self.name,float(p[0]),float(p[1]))
            z=tuple(Q(int(round(v*QSTEP)),QSTEP) for v in g)
            self.data[p]=z; self.calls+=1
        return self.data[p]

class Curvature:
    def __init__(self,name,regularity_factor=1):
        self.name=name; self.cache={}; self.calls=0
        self.regularity_factor=Q(regularity_factor)
        if self.regularity_factor < 1:
            raise ValueError("Regularity factor must be at least one")
    def bound(self,X):
        if self.name=="henon": return self.regularity_factor*Q(14,5)
        if X not in self.cache:
            x0,x1,y0,y1=X
            self.cache[X]=self.regularity_factor*ikeda_M_box(x0,x1,y0,y1,subdiv=2,bits=24)
            self.calls+=1
        return self.cache[X]

def box_info(name,X,oracle,curv):
    # The stencil lies inside X because each step is clipped to its half-width.
    x0,x1,y0,y1=X; cx=(x0+x1)/2; cy=(y0+y1)/2
    rx=(x1-x0)/2; ry=(y1-y0)/2; rinf=max(rx,ry)
    c=(cx,cy); zc=oracle.observe(c)
    slopes=[[None,None],[None,None]]
    M=curv.bound(X)
    hs=(optimal_centered_step(M,rx),optimal_centered_step(M,ry))
    for j,h in enumerate(hs):
        pm=list(c); pp=list(c); pm[j]-=h; pp[j]+=h
        zm=oracle.observe(tuple(pm)); zp=oracle.observe(tuple(pp))
        for r in range(2):
            d=(zp[r]-zm[r])/(2*h)
            rad=M*(h/2+rinf)+ETA/h
            slopes[r][j]=(d,rad)
    J=[]
    for r in range(2): J.append([iv(d-e,d+e) for d,e in slopes[r]])
    Gc=[iv(zc[r]-ETA,zc[r]+ETA) for r in range(2)]
    radx=(rx,ry)
    Gr=[]
    for r in range(2):
        v=Gc[r]
        for j in range(2): v=iadd(v,imul(J[r][j],iv(-radx[j],radx[j])))
        Gr.append(v)
    pred=[ETA+sum(slopes[r][j][1]*radx[j] for j in range(2)) for r in range(2)]
    pred_radius=max(pred)

    D=[[slopes[r][j][0] for j in range(2)] for r in range(2)]
    C=mat_inv(D)
    K=None; contraction=None; root=False
    if C is not None:
        CJ=interval_matrix_product(C,J)
        A=[]
        for i in range(2):
            row=[]
            for j in range(2): row.append(isub(iv(1 if i==j else 0),CJ[i][j]))
            A.append(row)
        norm=max(sum(imaxabs(A[i][j]) for j in range(2)) for i in range(2))
        contraction=norm
        center=[]
        for i in range(2):
            v=iv(c[i])
            for j in range(2): v=isub(v,imul(iv(C[i][j]),Gc[j]))
            center.append(v)
        K=[]
        for i in range(2):
            v=center[i]
            for j in range(2): v=iadd(v,imul(A[i][j],iv(-radx[j],radx[j])))
            K.append(v)
        root=(all(K[j][0]>(x0 if j==0 else y0) and K[j][1]<(x1 if j==0 else y1) for j in range(2)) and norm<1)
    excl=any(v[0]>0 or v[1]<0 for v in Gr)
    typ=classify_jury([J[0][0],J[0][1],J[1][0],J[1][1]]) if root else None
    return {"X":X,"center":c,"h":hs,"r":(rx,ry),"M":M,"J":J,"Gc":Gc,"G_range":Gr,
            "pred_radius":pred_radius,"K":K,"contraction":contraction,
            "excluded":excl,"root":root,"type":typ}

def subdivide(X):
    x0,x1,y0,y1=X; xm=(x0+x1)/2; ym=(y0+y1)/2
    return [(x0,xm,y0,ym),(xm,x1,y0,ym),(x0,xm,ym,y1),(xm,x1,ym,y1)]
