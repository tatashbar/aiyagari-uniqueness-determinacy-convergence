"""Exact differential of the transient five-price system."""
from fractions import Fraction as F
from itertools import permutations
if not __debug__: raise RuntimeError("Enable assertions")
a=F(1968,348743)
Y=[F(k,8000) for k in [8004,2003,819,45]]
A=[F(0),F(1,2000),F(1,2000),F(1,25)]
S=[F(i,2000) for i in (82,82,82,81,80)]
def column(b,t):
    v=[F(0)]*6
    v[t]=S[t-1]
    for j in range(-2,3):
        start=max(j,0)
        n=4+j-start
        d=[]
        for k in range(n):
            h=start+k-j
            d.append((a*Y[h]-F(6,25)*(1-a)*A[h])*(start+k==t)+F(1,4**h)*b*F(24,25)*(1-a)*(start<t<=start+k))
        first=sum(4**k*r for k,r in enumerate(d))/n
        x=0
        for k in range(n-1):
            x=x*F(1,4)+d[k]-first/4**k
            v[start+k+1]-=x
    return v[1:]
def det(cols):
    n=len(cols)
    s=0
    for p in permutations(range(n)):
        d=(-1)**sum(i>j for k,i in enumerate(p) for j in p[k+1:])
        for i,j in enumerate(p): d*=cols[i][j]
        s+=d
    return s
lo,hi=F(1355,100000),F(1357,100000)
for sign,b in [(-1,lo),(1,hi)]:
    d=det([column(b,t) for t in range(1,6)])
    print(b,d)
    assert sign*d>0
for k in range(16):
    d=det([column(hi if k>>j&1 else lo,j+1) for j in range(4)])
    assert d>F(1,10**7)
print('PASS opposite determinant signs and strictly positive leading minor')
