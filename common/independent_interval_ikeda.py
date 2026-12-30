#!/usr/bin/env python3
"""Independent Fraction interval verifier for the Ikeda benchmark.

Uses a separate interval class and Taylor evaluation to check the
trigonometric and Hessian bounds from the benchmark formulas.
"""
from fractions import Fraction as F
from math import factorial
from functools import lru_cache


class I2:
    __slots__=('lo','hi')
    def __init__(self,a,b=None):
        self.lo=F(a.lo if isinstance(a,I2) else a)
        self.hi=F(a.hi if isinstance(a,I2) and b is None else (a if b is None else b))
        if self.lo>self.hi: raise ValueError('invalid interval')
    def __add__(self,y):
        y=I2(y); return I2(self.lo+y.lo,self.hi+y.hi)
    __radd__=__add__
    def __neg__(self): return I2(-self.hi,-self.lo)
    def __sub__(self,y): return self+-I2(y)
    def __rsub__(self,y): return I2(y)+-self
    def __mul__(self,y):
        y=I2(y); p=(self.lo*y.lo,self.lo*y.hi,self.hi*y.lo,self.hi*y.hi)
        return I2(min(p),max(p))
    __rmul__=__mul__
    def inv(self):
        if self.lo<=0<=self.hi: raise ZeroDivisionError
        return I2(1/self.hi,1/self.lo)
    def __truediv__(self,y): return self*I2(y).inv()
    def __rtruediv__(self,y): return I2(y)*self.inv()
    def __pow__(self,n):
        if n==0:return I2(1)
        if n<0:return (self**(-n)).inv()
        if n%2:return I2(self.lo**n,self.hi**n)
        v=(self.lo**n,self.hi**n)
        return I2(0 if self.lo<=0<=self.hi else min(v),max(v))
    def absmax(self): return max(abs(self.lo),abs(self.hi))


def trig_box(theta):
    """Rational Taylor/Lagrange bounds and Lipschitz extension on theta."""
    m=(theta.lo+theta.hi)/2; rad=(theta.hi-theta.lo)/2; am=abs(m)
    s=sum(F((-1)**j)*m**(2*j+1)/factorial(2*j+1) for j in range(16))
    es=am**32/factorial(32)
    c=sum(F((-1)**j)*m**(2*j)/factorial(2*j) for j in range(17))
    ec=am**33/factorial(33)
    slo=max(F(-1),s-es-rad); shi=min(F(1),s+es+rad)
    clo=max(F(-1),c-ec-rad); chi=min(F(1),c+ec+rad)
    return I2(slo,shi),I2(clo,chi)


@lru_cache(maxsize=None)
def hessian_bound(rect, nsub=2, bits=24):
    """Independent exact rational upper bound on max_i,j sum_k |G_i,jk|."""
    xl,xu,yl,yu=map(F,rect); mmax=F(0); mu=F(9,10)
    for p in range(nsub):
      xa=xl+(xu-xl)*p/nsub; xb=xl+(xu-xl)*(p+1)/nsub
      for q in range(nsub):
        ya=yl+(yu-yl)*q/nsub; yb=yl+(yu-yl)*(q+1)/nsub
        x,y=I2(xa,xb),I2(ya,yb)
        den=1+x**2+y**2; theta=F(2,5)-6/den
        sn,cs=trig_box(theta)
        rp=((-sn,-cs),(cs,-sn))
        rpp=((-cs,sn),(-sn,-cs))
        t=(12*x/den**2,12*y/den**2)
        t2=((12/den**2-48*x**2/den**3,-48*x*y/den**3),
            (-48*x*y/den**3,12/den**2-48*y**2/den**3))
        for i in range(2):
          for j in range(2):
            row=F(0)
            for k in range(2):
              z=mu*(rp[i][j]*t[k]+rp[i][k]*t[j]+
                    (rpp[i][0]*x+rpp[i][1]*y)*t[j]*t[k]+
                    (rp[i][0]*x+rp[i][1]*y)*t2[j][k])
              row+=z.absmax()
            mmax=max(mmax,row)
    scale=1<<bits
    return F((mmax.numerator*scale+mmax.denominator-1)//mmax.denominator,scale)

