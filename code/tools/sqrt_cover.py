"""Dyadic counts with exceptional square-root budget. Same inputs as share_cover."""
from fractions import Fraction as F
from math import isqrt
from itertools import count
from pathlib import Path
from share_cover import check,band
import argparse,json

def price_cover(indices,N):
    if not indices:return [],F(0)
    assert indices==sorted(set(indices)) and 0<=indices[0]<=indices[-1]<N
    prev=[(0,None)]
    for j,b in enumerate(indices):
        prev.append(min((prev[i][0]+1+isqrt((b+1-indices[i])*N**5-1),i)
                        for i in range(j+1)))
    ans=[]
    j=len(indices)
    while j:
        i=prev[j][1]
        ans.append([str(F(indices[i],N)),str(F(1+indices[j-1],N))])
        j=i
    return ans[::-1], F(prev[-1][0],N**3)

def rounds(cfg):
    unresolved=[0,1]
    for n in count(1):
        N=2**(n+1)
        cells=[2*j+b for j in unresolved for b in (0,1)]
        unresolved=[]
        certs=[]
        for j in cells:
            a,b=F(j,N),F(j+1,N)
            roots=None if j in (0,N-1) else band(cfg,a,b,n,N)
            if roots is None: unresolved.append(j)
            else: certs.append(dict(alpha=[str(a),str(b)],roots=roots,count=len(roots)))
        cover,cost=price_cover(unresolved,N)
        yield dict(stage=n,additional=certs,exceptional_cover=cover,
                   sqrt_upper=str(cost),remaining_length=str(F(len(unresolved),N)))

if __name__=='__main__':
    if not __debug__:raise RuntimeError("enable assertions")
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("input")
    p.add_argument("epsilon",type=F)
    p.add_argument("--stage",type=int,help="stop after this many rounds")
    t=p.parse_args()
    assert 0<t.epsilon<1 and (t.stage is None or t.stage>0)
    cfg=json.loads(Path(t.input).read_text())
    check(cfg)
    for row in rounds(cfg):
        print(json.dumps(row),flush=True)
        if F(row["sqrt_upper"])<t.epsilon or row["stage"]==t.stage:break
