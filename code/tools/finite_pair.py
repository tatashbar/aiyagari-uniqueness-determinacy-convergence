"""Generate one exact paired-tree stationary exclusion test in SMT-LIB.

Usage: python3 finite_pair.py finite_pair.json > test.smt2
       python3 finite_pair.py finite_pair.json --solve
Needs z3-solver and exact integers or quoted rational strings. The return
interval I is [r_low,r_high], strictly inside (d,1/beta). The input "d" is
1 minus depreciation. A positive integer N sets both window and outer test.
An UNSAT result certifies at most one subcritical clearing rate in I.
SAT or unknown is inconclusive. This local test does not check E_N outside I.
"""
import sys, json
from fractions import Fraction as F
from itertools import count
from pathlib import Path
import z3 as Z

def build(cfg,mode="pair",amax=None):
    def rat(x):
        if type(x) not in (int,str): raise ValueError("supply exact rationals")
        return F(x)
    N=cfg["N"]
    alpha,beta,gamma,d,l,r = [rat(cfg[k]) for k in ("alpha","beta","gamma","d","r_low","r_high")]
    e = list(map(rat,cfg['e']))
    pi = list(map(rat,cfg['pi']))
    P = [list(map(rat,p)) for p in cfg['P']]
    labels=range(len(e))
    assert type(N) is int and N>=1 and 0<alpha<1 and 0<beta<1 and gamma>0
    assert 0<=d<1 and d<=l<=r<=1/beta and 0<min(e)
    assert mode in ("pair","negative","positive","outer")
    if mode=="pair":assert d<l<r<1/beta
    assert len(pi)==len(P)==len(e) and min(pi)>0 and sum(pi)==1
    assert all(len(row)==len(e) and min(row)>=0 and sum(row)==1 for row in P)
    assert all(sum(pi[i]*P[i][j] for i in labels)==pi[j] for j in labels)
    # The input chain is assumed irreducible and aperiodic.
    children=[[(j,p) for j,p in enumerate(row) if p] for row in P]
    target = alpha/(1-alpha)*sum(x*y for x,y in zip(e,pi))
    m,M=min(e),max(e)
    solver=Z.SolverFor("QF_NRA")
    add=solver.add
    counter=count()
    def var(name): return Z.Real(name+'_'+str(next(counter)))
    def named(name,expr):
        x=var(name)
        add(x==expr)
        return x
    def mulpow(x,n):
        if n==0:return Z.RealVal(1)
        if n==1:return x
        y=mulpow(x,n//2)
        return y*y*x if n%2 else y*y
    def pos_power(x,p):
        p=F(p)
        if p==0:return Z.RealVal(1)
        if p==1:return x
        y=var("pow")
        add(y>0)
        if p>0: add(mulpow(y,p.denominator)==mulpow(x,p.numerator))
        else: add(mulpow(y,p.denominator)*mulpow(x,-p.numerator)==1)
        return y
    def quotient(x,y):
        a=var("quot")
        add(y>0,a*y==x)
        return a
    if amax is not None:
        assert alpha<=amax<1
        mean=sum(x*y for x,y in zip(e,pi))
        targ=var("target")
        add(targ>=target,targ<=amax/(1-amax)*mean)
        target=targ
    if mode=="pair":
        Q=Z.RealVal(str(r)) if r**gamma.numerator <= (beta*r)**gamma.denominator else pos_power(Z.RealVal(str(beta*r)),1/gamma)
        B=quotient(M,1-Q)
        C=named("C",r*B+M)
        U1=gamma*pos_power(Z.RealVal(str(m)),-gamma-1)*B
        U2=beta*pos_power(Z.RealVal(str(m)),-gamma)/(1-beta*r)
        U=named("U",Z.If(U1>=U2,U1,U2))
        H=quotient(B+pos_power(C,gamma+1)*U/gamma,1-Q)
        add((r-d)*B>=target)
        R=[var("R") for _ in range(2)]
        add(R[0]>=l,R[1]<=r,R[0]<R[1])
    else:
        R=[var("R")]
        add(R[0]>=l,R[0]<=r)
    zero=Z.RealVal(0)
    def euler(u,a1,v):
        add(u>=v,Z.Or(a1==0,u==v))
    def outer(rate):
        # At zero all cash is consumed, and q=0. Nonnegative root on [d,R*].
        theta=var("theta")
        add(theta>=0,mulpow(theta,gamma.numerator)==mulpow(beta*rate,gamma.denominator))
        q=named("q",Z.If(rate<=theta,rate,theta))
        def rule(k,i,a,high):
            x=rate*a+e[i]
            if k==0:
                c=x if high else Z.RealVal(str(m))
                return (x-c,pos_power(c,-gamma))
            c,s=var("c"),var("s")
            add(c>=m,s>=0,c+s==x)
            u=pos_power(c,-gamma)
            v=sum(p*rule(k-1,j,s,high)[1] for j,p in children[i])
            euler(u,s,beta*rate*v)
            return s,u
        for k in range(1,N+1):
            for high in (True,False):
                if mode=="negative" and high:continue
                if mode=="positive" and not high:continue
                means=[zero]*(N+1)
                def forward(t,i,a,weight):
                    means[t]+=weight*a
                    if t<N:
                        s,_=rule(k,i,a,high)
                        for j,p in children[i]:forward(t+1,j,s,p*weight)
                for i in labels:forward(0,i,zero,pi[i])
                for n in range(1,N+1):
                    if high:add((rate-d)*means[n]<=target)
                    else:add((1-q)*target<=(rate-d)*((1-q)*means[n]+M*mulpow(q,n)))
    for rate in R:outer(rate)
    if mode!="pair":return solver
    def pair():
        a,b=var("a"),var("a")
        h=H*(R[1]-R[0])
        add(a>=0,b>=0,a<=B,b<=B,b-a<=h,a-b<=h)
        return (a,b)
    means=[zero,zero]
    def visit(t,i,a,w):
        if t==0:
            for j in range(2):means[j]+=w*a[j]
        s=pair()
        u=[]
        for j in range(2):
            c=var("c")
            add(c+s[j]==R[j]*a[j]+e[i],c>=m,c<=C)
            u.append(pos_power(c,-gamma))
        if t<N:
            vals=[(p,visit(t+1,k,s,p*w)) for k,p in children[i]]
            for j in range(2):
                euler(u[j],s[j],beta*R[j]*sum(p*v[j] for p,v in vals))
        return u
    for i in labels:
        weights=[var("mass") for _ in range(3)]
        add(sum(weights)==pi[i])
        for w in weights:
            add(w>=0)
            visit(-N,i,pair(),w)
    for j in range(2):add((R[j]-d)*means[j]==target)
    return solver

if __name__=="__main__":
    if not __debug__: raise RuntimeError("enable assertions")
    problem=build(json.loads(Path(sys.argv[1]).read_text()))
    if "--solve" in sys.argv:
        problem.set(timeout=10000)
        print(problem.check())
    else:print(problem.to_smt2())
