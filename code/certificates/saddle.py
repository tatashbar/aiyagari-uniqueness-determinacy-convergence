"""Rational Jacobian and root count for the five-coordinate transition."""
from fractions import Fraction as F
from itertools import permutations

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

alpha = F(1968,348743)
b = F(1163,10000)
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
def p(x):
    value = 0
    for perm in permutations(range(5)):
        d = (-1)**sum(i>j for k,i in enumerate(perm) for j in perm[k+1:])
        for i,j in enumerate(perm):
            d *= (x if i==j else 0)-J[i][j]
        value += d
    return value

trace = sum(J[i][i] for i in range(5))
det = -p(0)
print("trace, determinant:", trace,det)
boxes = [(F(x),F(y)) for x,y in (("-1","-.9999"),(".047",".048"),("1.053","1.054"))]
for l,u in boxes:
    assert p(l)*p(u) < 0
    print(l,u,"signs", "+" if p(l)>0 else "-", "+" if p(u)>0 else "-")
def corners(i=0,s=0,d=1):
    if i == 3:
        yield trace-s, det/d
        return
    for x in boxes[i]:
        yield from corners(i+1,s+x,d*x)

sd = list(corners())
print("Remaining sum and product ranges (decimal display only):")
for vals in zip(*sd):
    print(float(min(vals)),float(max(vals)))
for s,d in sd:
    assert abs(s)<F(3,20) and F(1,100)<d<F(1,50)
assert F(3,20)**2 < 4*F(1,100)
print("PASS: four stable eigenvalues, one unstable, none zero.")
