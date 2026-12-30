#!/usr/bin/env python3
"""Rational interval helpers for the independent Krawczyk audit.

Used by audit_inherited.py to reconstruct the certificates from the saved
tree and measurement ledger. Ikeda bounds use the independent interval
implementation.
"""
from fractions import Fraction as Q
from pathlib import Path
import csv,json,math,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(Path(__file__).resolve().parents[2] / "common"))
from independent_interval_ikeda import I2,trig_box,hessian_bound

ETA=Q(1,1<<21); QSTEP=1<<20
BOUNDS={"henon":(Q(-2),Q(2),Q(-2),Q(2)),"ikeda":(Q(-1,2),Q(7,2),Q(-3),Q(5))}
def iv(a,b=None): return (Q(a),Q(a if b is None else b))
def add(a,b): return a[0]+b[0],a[1]+b[1]
def neg(a): return -a[1],-a[0]
def sub(a,b): return add(a,neg(b))
def mul(a,b):
    p=(a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]);return min(p),max(p)
def absmax(a): return max(abs(a[0]),abs(a[1]))
def matinv(A):
    d=A[0][0]*A[1][1]-A[0][1]*A[1][0]
    if not d:return None
    return [[A[1][1]/d,-A[0][1]/d],[-A[1][0]/d,A[0][0]/d]]
def exact_G_interval(name,x,y):
    if name=="henon":
        g1=add(sub(sub(iv(1),mul(iv(Q(7,5)),iv(x*x))),iv(x)),iv(y))
        return (g1,iv(Q(3,10)*x-y))
    den=I2(1+x*x+y*y);theta=I2(Q(2,5))-I2(6)/den
    sn,cs=trig_box(theta);mu=Q(9,10)
    gx=I2(1)+mu*(I2(x)*cs-I2(y)*sn)-I2(x)
    gy=mu*(I2(x)*sn+I2(y)*cs)-I2(y)
    return (gx.lo,gx.hi),(gy.lo,gy.hi)
def dyadic_opt_h(M,available):
    target=2*ETA/M;s=1<<20
    n=math.isqrt((target.numerator*s*s)//target.denominator)
    opts={min(available,Q(max(1,n),s)),min(available,Q(max(1,n+1),s))}
    return min(opts,key=lambda h:M*h/2+ETA/h)
def prodmat(A,B):
    return [[add(mul(iv(A[i][0]),B[0][j]),mul(iv(A[i][1]),B[1][j])) for j in range(2)] for i in range(2)]
def jury(B):
    a,b,c,d=B;det=sub(mul(a,d),mul(b,c));tr=add(a,d)
    j0=neg(add(tr,det));jp=add(iv(4),add(mul(iv(2),tr),det));jm=det
    if j0[0]>0 and jm[0]>0 and jp[0]>0:return "sink"
    if (jm[0]>0 and jp[1]<0) or (jm[1]<0 and jp[0]>0):return "saddle"
    p0=mul(j0,jm);p1=mul(j0,jp)
    if p0[1]<0 and p1[1]<0:return "source"
    return None