#!/usr/bin/env python3
"""Interval proof for stationary clearing with four deterministic stages.
Python 3.9+, standard library only. Every interval endpoint is an integer
multiple of 10^(-24). No floating point or library transcendental functions.
"""
from fractions import Fraction as F
from functools import lru_cache
from collections import Counter
from math import factorial

S=10**24

class I:
    __slots__=('l','u')
    def __init__(self,l,u):
        assert l<=u
        self.l,self.u=l,u
    def __add__(a,b):
        return I(a.l+b.l,a.u+b.u)
    def __sub__(a,b):
        return I(a.l-b.u,a.u-b.l)
    def __mul__(a,b):
        if a.l>=0 and b.l>=0:
            return I(a.l*b.l//S,-((-a.u*b.u)//S))
        v=(a.l*b.l,a.l*b.u,a.u*b.l,a.u*b.u)
        return I(min(v)//S,-((-max(v))//S))
    def __truediv__(a,b):
        assert b.l>0
        return I(a.l*S//(b.u if a.l>=0 else b.l),-((-a.u*S)//(b.l if a.u>=0 else b.u)))
    def __repr__(a):
        return '[%d,%d]/10^24'%(a.l,a.u)
def q(n,d=1): return I(n*S//d,-((-n*S)//d))
def band(l,u): return I(q(l).l,q(u).u)
Z,O,T=q(0),q(1),q(2)
Y=[q(i,8000) for i in [8004,2003,819,45]]
D,target=q(1,100),q(984,100000)
B=band(F(11628,100000),F(11631,100000))
R0=q(1,4)
def smalllog(x):
    # x in [1,2]: log(x) = 2 sum z^(2k+1)/(2k+1), z=(x-1)/(x+1).
    assert S<=x.l<=x.u<=2*S
    z=(x-O)/(x+O)
    y=z*z
    t=Z
    for k in range(23,-1,-1):
        t=q(1,2*k+1)+y*t
    assert F(2,49*3**49)/(1-F(1,9))<F(1,S)
    return T*z*t + I(0,1)
LN2=smalllog(T)
def ex(x):
    assert -2*S//5 <= x.l<=x.u<=2*S//5
    # Taylor remainder at degree 20 bounded by exp(.4)*.4^21/21! < 10^-24
    assert 3*F(2,5)**21 / factorial(21)<F(1,S)
    t=O
    for k in range(20,0,-1):
        t=O+x*t/q(k)
    return t+I(-1,1)
@lru_cache(None)
def growth_at(r):
    x=4*r
    assert x>0
    n=0
    while x<S: x*=2; n-=1
    while x>=2*S: x//=2; n+=1
    # x may have rounded down by one half-unit for 4r>=2.
    t=smalllog(I(x,x+1))+q(n)*LN2
    return ex(B*t)*R0
class J:
    """Value and derivative with respect to the gross return."""
    __slots__=('v','d')
    def __init__(self,v,d=Z): self.v,self.d=v,d
    def __add__(a,b): return J(a.v+b.v,a.d+b.d)
    def __sub__(a,b): return J(a.v-b.v,a.d-b.d)
    def __mul__(a,b): return J(a.v*b.v,a.d*b.v+a.v*b.d)
    def __truediv__(a,b):
        c=a.v/b.v
        return J(c,(a.d-c*b.d)/b.v)
def check(lo,hi,core):
    r=I(lo,hi)
    g=I(growth_at(lo).l,growth_at(hi).u)
    if core:
        v=lambda x:x.v
        y=list(map(J,Y))
        z,o=J(Z),J(O)
        g,r=J(g,B*g/r),J(r,O)
        d,t=J(D),J(target)
    else:
        v=lambda x:x
        y,z,o,d,t=Y,Z,O,D,target
    rp=[o,r,r*r,r*r*r]
    gp=[o,g,g*g,g*g*g]
    @lru_cache(None)
    def block(start,end):
        # start inclusive, end exclusive. The proposed block consumes C*g^i.
        n=end-start
        if n==1: return y[start],y[start],z
        den=sum((rp[n-1-j]*gp[j] for j in range(n)),z)
        num=sum((rp[n-1-j]*y[start+j] for j in range(n)),z)
        c=num/den
        assets=z
        for k in range(n-1):
            a=z
            for j in range(k+1):
                for h in range(k+1,n):
                    a=a+(y[start+j]*gp[h]-y[start+h]*gp[j])*rp[k-j+n-1-h]
            if v(a).u<0: return None
            assets=assets+a
        return c,c*gp[n-1],assets/den
    kept=0
    for mask in range(8):
        start=0
        prev=z
        total=z
        for end in range(1,5):
            if end<4 and not (mask & (1<<(end-1))): continue
            parts=block(start,end)
            if parts is None: break
            initial,final,saved=parts
            if v(prev*g).l>v(initial).u: break
            prev=final
            total=total+saved
            start=end
        else:
            kept+=1
            f=(r-d)*total-t
            if core:
                if mask!=0 or f.d.l<=0: return False
            elif hi<R0.l:
                if f.u>=0: return False
            else:
                assert lo>R0.u
                if f.l<=0: return False
    assert kept>0
    return True
def verify(left,right,core):
    counts=Counter()
    def split(lo,hi,depth):
        if check(lo,hi,core):
            counts[depth]+=1
        else:
            if depth>=48: raise RuntimeError((lo,hi))
            mid=(lo+hi)//2
            assert lo<mid<hi
            split(lo,mid,depth+1)
            split(mid,hi,depth+1)
    split(q(left,1000).l,q(right,1000).u,0)
    print('R in [%s,%s]/1000: %s leaves, maximum depth %s'%(left,right,sum(counts.values()),max(counts)),flush=True)
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Run without -O')
    verify(10,249,False)
    verify(249,251,True)
    verify(251,600,False)
    print('PASS: unique stationary clearing at 1/4 for every b in [0.11628,0.11631].')
