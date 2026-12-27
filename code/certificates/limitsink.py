"""Limiting tangent of the joint failure example as reciprocal curvature tends to zero."""
from fractions import Fraction as F
from itertools import permutations

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

alpha = F(656,99581)
b = F(0)
R = F(1,4)
S = F(41,1000)
Y = [F(k,8000) for k in (8004,2003,819,45)]
a = [F(0),F(1,2000),F(1,2000),F(1,25),F(0)]
assert sum(a) == S
for j in range(4):
    assert R*a[j]+Y[j]-R**j == a[j+1]

def saving(i, z):
    # Tangent vector: x0, incoming assets at 1 and 2, x1, x2, x3.
    dx = [z[0], z[3], z[4], z[5]]
    da = 0 if i == 0 else z[i]
    dlog = 0
    flows = []
    for k in range(4-i):
        h = i+k
        dr = -F(6,25)*(1-alpha)*dx[k]
        if k:
            dlog += b*dr/R
        d = dr*a[h] + alpha*dx[k]*Y[h] - R**h*dlog
        flows.append(d if k else d+R*da)
    dc = sum(d/R**k for k,d in enumerate(flows))/(4-i)
    return flows[0]-dc

basis = [[int(i==j) for i in range(6)] for j in range(6)]
d0,d1,d2 = [[saving(i,v) for v in basis] for i in range(3)]
g = [sum(q)-S*v[3] for q,v in zip(zip(d0,d1,d2),basis)]
assert g[5] != 0 and d1[5] == d2[5] == d2[4] == 0
print("Clearing derivative in x3:", g[5])
row = [-g[j]/g[5] for j in range(5)]
J = [basis[3][:5], [d0[j]+d0[5]*row[j] for j in range(5)],
     d1[:5], basis[4][:5], row]
assert J[1][1] == -d1[1] and J[1][2] == -d2[2]
assert d1[1] == F(1,6) and d2[2] == F(1,8)
m=F(2,9)
Yz=F(1,4)
Ybar=m*(sum(Y)+Yz/2)
assert alpha == F('.24')*m*S/(Ybar+F('.24')*m*S)
assert (Yz+2*R)*R<1 and (Y[3]+2*R)*R<Yz
def asset_derivatives(t):
    out=[F(0)]
    for j in range(4):
        out.append(R*out[-1]+a[j]-R**j*(t+j*b/R))
    return out[1:]
dA=asset_derivatives(0)
dc=dA[-1]/(dA[-1]-asset_derivatives(1)[-1])
dA=asset_derivatives(dc)
assert dA[-1]==0
excess=S+F('.24')*sum(dA)
assert excess == -F(87577,400000)
print("C'(1/4), excess derivative:",dc,excess)
def mul(A,B):
    return [[sum(s*t for s,t in zip(r,c)) for c in zip(*B)] for r in A]
def norm(A):return max(sum(map(abs,r)) for r in A)
M=J
for k in range(1,25):
    if k<24:M=mul(M,J)
print("norm times 10000 rounded up", -(-10000*norm(M)//1))
assert norm(M)<F(1,1000) and g[5]==F(378396,2489525)
print("PASS negative crossing and stable sink")
assert F(1,10**20)/F('.01') < alpha**4/64
print("PASS strict small-discount limit")
