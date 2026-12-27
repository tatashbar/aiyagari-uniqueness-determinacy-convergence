"""Primitive convergence test for deterministic spells ending at branching dates."""
from fractions import Fraction as F
if not __debug__: raise RuntimeError("enable assertions")
alpha=F(1,4); beta=F(24,25); z=F(3,2)
n=12
e=[F(1)]+[F(i,10000) for i in range(1,n)]+[F(101,100)]
q=F(1,1000)
P=[{i+1:F(1)} for i in range(n-1)]+[{0:1-q,n:q},{0:F(1)}]
pi=[1/(n+q)]*n+[q/(n+q)]
assert sum(pi)==1 and len(set(e))==n+1 and min(e)>0
assert all(sum(row.values())==1 and min(row.values())>0 for row in P)
assert all(sum(pi[i]*row.get(j,0) for i,row in enumerate(P))==p for j,p in enumerate(pi))
# From 0 return loops have consecutive lengths n and n+1.
L=sum(p*w for p,w in zip(pi,e))
v=[(1-alpha)*w/alpha/L for w in e]
low=sum(pi[i]*max(v[i]-z*sum(p*v[j] for j,p in row.items()),0) for i,row in enumerate(P))-(1+beta)*z
assert low>0
# Finite upper solution by iteration from a constant supersolution.
H=[max(v)/(z-1)]*(n+1)
for _ in range(30):
    H=[max((H[i]+v[i])/z for i,row in enumerate(P) if j in row) for j in range(n+1)]
assert all(z*H[j]>=H[i]+v[i] for i,row in enumerate(P) for j in row)
for i,row in enumerate(P):
    if len(row)>1:
        gap=z*(1-beta)/sum(p/v[j] for j,p in row.items())-H[i]-v[i]
        assert gap>0
        print('branch',i,'reset slack',gap)
print('growth test slack', low)
print('PASS sufficient S and G test')
