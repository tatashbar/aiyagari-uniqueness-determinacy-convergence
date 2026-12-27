"""Direct periodic price indices. Three two-phase boxes in the phase example.
Python >=3.9, standard library only. Independent of comp.py and unique.py.
Each ordered pair (x0,x1) is relative to the stationary capital.
"""
from fractions import Fraction as F
from math import floor,ceil
if not __debug__: raise RuntimeError("enable assertions")
N=10**35
class I:
    def __init__(self,l,h=None):
        self.l=F(floor(F(l)*N),N)
        self.h=F(ceil(F(l if h is None else h)*N),N)
        assert self.l<=self.h
    def __neg__(s):return I(-s.h,-s.l)
    def __add__(s,t):return I(s.l+t.l,s.h+t.h)
    def __sub__(s,t):return s+(-t)
    def __mul__(s,t):
        r=[a*b for a in (s.l,s.h) for b in (t.l,t.h)]
        return I(min(r),max(r))
    def __truediv__(s,t):
        assert t.l>0
        return s*I(1/t.h,1/t.l)
    def size(s):return max(-s.l,s.h)
    def __str__(s):return '[%s,%s] / 10^35'%(s.l*N,s.h*N)
def power(x,p):
    # |binom(p,j)| <= 1 by the recurrence, for |p| <= 1.
    y=x-I(1)
    assert abs(p)<=1 and y.size()<F(1,25)
    z=t=I(1)
    for j in range(1,29):
        t=t*y*I((p+1-j)/j)
        z=z+t
    error=F(1,25)**29/(1-F(1,25))
    return z+I(-error,error)
class D:
    def __init__(s,x,u=I(0),v=I(0)):
        s.x,s.u,s.v=x,u,v
    def __neg__(s):return D(-s.x,-s.u,-s.v)
    def __add__(s,t):return D(s.x+t.x,s.u+t.u,s.v+t.v)
    def __sub__(s,t):return s+(-t)
    def __mul__(s,t):
        return D(s.x*t.x,s.x*t.u+s.u*t.x,s.x*t.v+s.v*t.x)
    def __pow__(s,p):
        assert type(p) is F
        x=power(s.x,p)
        a=I(p)*x/s.x
        return D(x,a*s.u,a*s.v)
    def __truediv__(s,t):
        c=s.x/t.x
        return D(c,(s.u-c*t.u)/t.x,(s.v-c*t.v)/t.x)
def q(x):return D(I(x))
alpha=F(4,2741)
b=F('.0924')
Y=list(map(q,['1.001','.2008','.0618','.0036','.75']))
S=q('.024')
def residual(center,rad,split):
    X=[D(I(x-rad,x+rad),I(j==0),I(j==1)) for j,x in enumerate(center)]
    W=[x**alpha for x in X]
    R=[q('.1')*(q(1)+x**(alpha-1)) for x in X]
    G=[q('.2')*(q(5)*r)**b for r in R]
    assert all(w.x.l>F('.99') and w.x.h<F('1.01') for w in W)
    assert all(g.x.h<F('.21') for g in G) and all(r.x.h<F('.21') for r in R)
    # The goods residual from demand less capital multiplied by a positive scalar.
    E=[-S*x for x in X]
    for t in (0,1):
        # Build the final block backwards from consumption c_j=H_j c_initial.
        i=int(split and t==0)
        H=[q(1)]
        for j in range(i+1,4):H.append(H[-1]*G[(t+j)%2])
        a=z=q(0)
        for j in range(3,i-1,-1):
            k=(t+j)%2
            a=(a+Y[j]*W[k])/R[k]
            z=(z+H[j-i])/R[k]
        c=a/z
        if i:
            assert (c-G[1]*Y[0]*W[0]).x.l>0
            assert (Y[0]*W[0]).x.l>F('.95')
        else:assert c.x.l>F('.95')
        assert (c*H[-1]).x.h<F('.01')
        v=q(0)
        for j in range(i,3):
            k=(t+j)%2
            v=R[k]*v+Y[j]*W[k]-c*H[j-i]
            assert v.x.l>F('.0003')
            E[1-k]=E[1-k]+v
    # Strict resets in states 3 and Z by comparison to each successor.
    assert F('.21')*F('.01')<F('.75')*F('.99')
    assert F('.21')*F('.75')*F('1.01')<F('.95')
    return E
def check(C,B,sign,split=False):
    C=list(map(F,C));B=[list(map(I,r)) for r in B]
    rad=F(1,10**12)
    assert ((B[0][0]*B[1][1]-B[0][1]*B[1][0])*I(sign)).l>0
    E=residual(C,0,split)
    A=residual(C,rad,split)
    det=A[0].u*A[1].v-A[1].u*A[0].v
    assert (det*I(sign)).l>0
    for i,(c,d) in enumerate(B):
        assert (c*E[0].x+d*E[1].x).size()<rad/100
        row=(I(i==0)-c*A[0].u-d*A[1].u).size()+(I(i==1)-c*A[0].v-d*A[1].v).size()
        assert row<F(1,100)
    if split:assert (C[0]-rad)/(C[1]+rad)>F('1.046')
    print('extra reset',split,'index',sign,'determinant',det)
check([1,1],[['-87192.42155','87082.75648'],['87082.75648','-87192.42155']],1)
check(['1.013559150965314403132','.985522094281127622537'],
      [['39755.5563','-41667.6230'],['-45453.7214','47399.3421']],-1)
check(['1.021471308378913016164','.976186479711703699387'],
      [['-144.94615','39.35847'],['-91.83204','-12.27228']],1,True)
print("PASS two distinct alternating orbits. Determinant signs +1,-1,+1.")
