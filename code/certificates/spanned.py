"""Exact check of a four-state D without S or G example."""
from fractions import Fraction as F
from itertools import product
if not __debug__:
    raise RuntimeError("Run with assertions enabled")
a, beta, r = F(9,10), F(1,10), 3
H = [F('.100'), F('.101')]
nodes = list(product(range(2), repeat=2))
P = [[F(int(j==k),2) for k,l in nodes] for i,j in nodes]
e = [10*H[i]-H[j] for i,j in nodes]
h = [H[i] for i,j in nodes]
assert len(set(e))==4
for s,row in enumerate(P):
    assert sum(row)==1
    assert len({x for x,q in zip(e,row) if q})==2
    assert len({x for x,q in zip(h,row) if q})==1
    assert h[s]==beta*(e[s]+sum(x*q for x,q in zip(h,row)))
    for col in zip(*P):
        assert sum(x*y for x,y in zip(row,col))==F(1,4)
L=sum(e)/4
Jmax=(max(h)-sum(h)/4)/(L*beta)
assert L==F('.9045') and Jmax==F(10,1809)<a/(1-a)
V=(1-a)*max(e)/L
M=(max(e)/min(e))**2
assert r>1/a and beta*r*M<a
U=V/(a-beta*r*M)
coef=(V+M*r*U)/(a*a*(1-beta)*(r-1))
print("D comparison coefficient",coef)
assert coef<F('.43')
print("PASS four-state risky example for all positive depreciation rates through one")
