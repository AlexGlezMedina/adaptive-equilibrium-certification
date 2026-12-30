#!/usr/bin/env python3
"""Exact-rational, conservative Hessian bound for the Ikeda map.

Sine and cosine are enclosed by rational Taylor polynomials with Lagrange
remainders, then extended over angle intervals using |sin'|, |cos'| <= 1.
All interval operations and the final upward dyadic rounding use Fraction.
"""
from fractions import Fraction as Q
from math import isqrt
from functools import lru_cache
from math import factorial


class I:
    __slots__ = ("lo", "hi")
    def __init__(self, lo, hi=None):
        if isinstance(lo, I): self.lo, self.hi = lo.lo, lo.hi; return
        self.lo = Q(lo); self.hi = Q(lo if hi is None else hi)
        if self.lo > self.hi: raise ValueError("reversed interval")
    def __add__(self, other):
        o=I(other); return I(self.lo+o.lo,self.hi+o.hi)
    __radd__=__add__
    def __neg__(self): return I(-self.hi,-self.lo)
    def __sub__(self, other): return self+-I(other)
    def __rsub__(self, other): return I(other)+-self
    def __mul__(self, other):
        o=I(other); p=(self.lo*o.lo,self.lo*o.hi,self.hi*o.lo,self.hi*o.hi)
        return I(min(p),max(p))
    __rmul__=__mul__
    def __truediv__(self, other): return self*I(other).reciprocal()
    def __rtruediv__(self, other): return I(other)*self.reciprocal()
    def __pow__(self, n):
        if n==0: return I(1)
        if n<0: return (self**(-n)).reciprocal()
        if n%2:
            return I(self.lo**n,self.hi**n)
        vals=(self.lo**n,self.hi**n)
        return I(Q(0) if self.lo<=0<=self.hi else min(vals),max(vals))
    def reciprocal(self):
        if self.lo<=0<=self.hi: raise ZeroDivisionError("interval contains zero")
        return I(1/self.hi,1/self.lo)
    def abs_upper(self): return max(abs(self.lo),abs(self.hi))


@lru_cache(maxsize=None)
def _sin_cos_point(c):
    """Rational Taylor enclosures at c, valid for |c| <= 5.6."""
    c=Q(c); a=abs(c)
    ps=sum(((-1)**k)*c**(2*k+1)/factorial(2*k+1) for k in range(16))
    es=a**32/factorial(32)
    pc=sum(((-1)**k)*c**(2*k)/factorial(2*k) for k in range(17))
    ec=a**33/factorial(33)
    return I(ps-es,ps+es),I(pc-ec,pc+ec)


def _sin_cos_interval(t):
    """Enclose sin/cos on t by Taylor at its midpoint and |f'| <= 1."""
    c=(t.lo+t.hi)/2; rad=(t.hi-t.lo)/2
    s0,c0=_sin_cos_point(c)
    s=I(max(Q(-1),s0.lo-rad),min(Q(1),s0.hi+rad))
    co=I(max(Q(-1),c0.lo-rad),min(Q(1),c0.hi+rad))
    return s,co


def ikeda_M_box(xlo, xhi, ylo, yhi, subdiv=2, bits=24):
    """Bound max_{i,j} sum_k |d_jk G_i| on a box, exactly and upward."""
    def ceil_dyadic(a, e):
        scale=1<<e; n=a.numerator*scale; d=a.denominator
        return Q((n+d-1)//d,scale)

    best=Q(0); mu=Q(9,10)
    for ix in range(subdiv):
        xa=Q(xlo)+(Q(xhi)-Q(xlo))*ix/subdiv
        xb=Q(xlo)+(Q(xhi)-Q(xlo))*(ix+1)/subdiv
        for iy in range(subdiv):
            ya=Q(ylo)+(Q(yhi)-Q(ylo))*iy/subdiv
            yb=Q(ylo)+(Q(yhi)-Q(ylo))*(iy+1)/subdiv
            x,y=I(xa,xb),I(ya,yb)
            s=x**2+y**2; one=1+s
            theta=Q(2,5)-6/one
            sn,co=_sin_cos_interval(theta)
            Rp=((-sn,-co),(co,-sn))
            Rpp=((-co,sn),(-sn,-co))
            tx,ty=12*x/one**2,12*y/one**2
            txx,tyy=12/one**2-48*x**2/one**3,12/one**2-48*y**2/one**3
            txy=-48*x*y/one**3
            tv=(tx,ty); t2=((txx,txy),(txy,tyy))
            for i in range(2):
                for j in range(2):
                    row=Q(0)
                    for k in range(2):
                        h=mu*(Rp[i][j]*tv[k]+Rp[i][k]*tv[j]+
                               (Rpp[i][0]*x+Rpp[i][1]*y)*tv[j]*tv[k]+
                               (Rp[i][0]*x+Rp[i][1]*y)*t2[j][k])
                        row += h.abs_upper()
                    best=max(best,row)
    return ceil_dyadic(best,bits)

