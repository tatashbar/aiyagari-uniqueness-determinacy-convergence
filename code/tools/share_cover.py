"""Exact finite stationary price counts with an exceptional length budget.
Rational primitives, positive transition matrix, nonconstant earnings.
Use python share_cover.py finite_pair.json 1/10 [--stage 1]. No default timeout.
The solver must decide each QF_NRA query. A solver failure raises an error.
Stages can be computationally prohibitive even for very small examples.
"""
import argparse,json
from fractions import Fraction as F
from pathlib import Path
from itertools import count
from functools import lru_cache
import z3 as z
from finite_pair import build

def band(cfg, a, b, n, cells):
    assert 0<a<=b<1 and cells>=1 and n>=1
    d=F(cfg["d"]);top=1/F(cfg["beta"])
    def price(i): return d+(top-d)*i/cells
    @lru_cache(None)
    def empty(i,j,mode):
        c=dict(cfg,N=n,alpha=str(a),r_low=str(price(i)),r_high=str(price(j)))
        solver=build(c,mode,b)
        ans=solver.check()
        if ans==z.unknown: raise RuntimeError(solver.reason_unknown())
        return ans==z.unsat
    # A directed edge is either a certified constant-sign interval, or
    # an interior isolated crossing certified by an opposite endpoint sign.
    # The sign at d is negative by bounded supply and positive odds.
    paths={0:(-1,[])}
    for i in range(cells):
        if i not in paths:continue
        sign,path=paths[i]
        if empty(i,i+1,"negative" if sign<0 else "positive"):
            paths[i+1]=(sign,path)
        if not i:continue
        for j in range(i+1,cells):
            if j in paths:continue
            if not empty(j,j,"positive" if sign<0 else "negative"):continue
            if empty(i,j,"pair"):
                paths[j]=(-sign,path+[[str(price(i)),str(price(j))]])
    if cells not in paths:return None
    sign,path=paths[cells]
    assert sign==1 and len(path)%2==1
    return path

def check(cfg):
    assert all(type(x) in (int,str) for x in cfg['e'])
    assert len(set(map(F,cfg['e'])))>1
    assert all(F(x)>0 for row in cfg['P'] for x in row)
    build(cfg,"outer") # check primitive data and supplied stationary marginal
def stage(cfg,n):
    # Re-test the current dyadic grid. Uniform certificates around every
    # regular share persist at later stages under restriction of the band.
    N=2**(n+1)
    result=[]
    for j in range(1,N-1):
        a,b=F(j,N),F(j+1,N)
        roots=band(cfg,a,b,n,N)
        if roots is not None:result.append(dict(alpha=[str(a),str(b)],roots=roots,count=len(roots)))
    return dict(stage=n,remaining=str(1-F(len(result),N)),certificates=result)

if __name__=="__main__":
    if not __debug__: raise RuntimeError("enable assertions")
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("input");p.add_argument("epsilon",type=F)
    p.add_argument("--stage",type=int,help="run just one finite stage")
    t=p.parse_args()
    assert 0<t.epsilon<1 and (t.stage is None or t.stage>0)
    cfg=json.loads(Path(t.input).read_text())
    check(cfg)
    for n in ([t.stage] if t.stage else count(1)):
        row=stage(cfg,n)
        print(json.dumps(row),flush=True)
        if F(row["remaining"])<t.epsilon:break
