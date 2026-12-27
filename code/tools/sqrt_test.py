"""Independent exhaustive test for the grouping step on all 8-cell grids."""
from fractions import Fraction as F
from itertools import combinations
from sqrt_cover import price_cover
if not __debug__: raise RuntimeError("enable assertions")
N=8
total=0
def up(x):
    a=0
    while F(a*a,N**6)<x:a+=1
    return F(a,N**3)
table={k:up(F(k,N)) for k in range(1,N+1)}
for mask in range(1<<N):
    U=[i for i in range(N) if mask>>i&1]
    cover,bound=price_cover(U,N)
    spans=[tuple(map(F,c)) for c in cover]
    assert all(any(x<=F(i,N)<F(i+1,N)<=y for x,y in spans) for i in U)
    assert sum(table[int(N*(y-x))] for x,y in spans)==bound
    for k in range(len(U)):
        for subset in combinations(range(1,len(U)),k):
            split=(0,)+subset+(len(U),)
            assert sum(table[U[j-1]-U[i]+1] for i,j in zip(split,split[1:]))>=bound
            total+=1
print('PASS 256 masks and',total,'ordered partitions. Full and empty sets included.')
