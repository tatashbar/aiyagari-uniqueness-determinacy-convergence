"""Build one finite feasibility problem from Section 5, for rational data.
Needs z3-solver. All constants are exact. No search over infinite lists.
"""
from fractions import Fraction as F
from itertools import count
from pathlib import Path
import json, sys
import z3 as Z

def build(cfg):
    b, k, M = cfg['b'],cfg['k'],cfg['M']
    n = len(M)
    assert n and b>=2 and k>=1 and M==sorted(M) and min(M)>0
    assert all(type(v) is int for v in [b,k,*M])
    def rat(x):
        if not isinstance(x,(str,int)): raise ValueError('Use strings for fractions.')
        return F(x)
    A,alpha,beta,gamma,d = [rat(cfg[t]) for t in ('A','alpha','beta','gamma','d')]
    assert A>0 and 0<alpha<1 and 0<beta<1 and gamma>0 and 0<=d<=1
    e = list(map(rat,cfg['e']))
    P = [list(map(rat,row)) for row in cfg['P']]
    m=len(e)
    assert min(e)>0 and len(P)==m and all(len(row)==m and min(row)>=0 and sum(row)==1 for row in P)
    # The theorem presumes that P is irreducible and aperiodic.
    solver=Z.SolverFor("QF_NRA")
    add=solver.add
    serial=count()
    def var(name):
        return Z.Real(name+'_'+str(next(serial)))
    def named(name,x):
        y=var(name);add(y==x);return y
    def power(x,q):
        # This helper is used only with positive bases.
        q=F(q)
        if q==0: return Z.RealVal(1)
        if q==1: return x
        z=var('power')
        add(z>0)
        def mul(x,n):
            if n==0: return Z.RealVal(1)
            a=mul(x,n//2)
            return a*a*x if n%2 else a*a
        if q>0: add(mul(z,q.denominator)==mul(x,q.numerator))
        else: add(mul(z,q.denominator)*mul(x,-q.numerator)==1)
        return z
    def within(x):
        add(x>=F(1,b),x<=b)
    # Allocating the full atom bound per label avoids discrete label variables.
    # Caratheodory compression makes this equivalent for the finite test.
    atoms=[]
    for i in range(m):
        for _ in range(m+3*n+3):
            w,a=var('weight'),var('wealth')
            add(w>=0,a>=0)
            atoms.append((i,w,a))
    add(sum(w for i,w,a in atoms)==1)
    K0=named('K0',sum(w*a for i,w,a in atoms));within(K0)
    for j,x in enumerate(M,1):
        add(sum(w*Z.If(a>=x,a-x,0) for i,w,a in atoms)<=F(1,j))
    p=[sum(w for i,w,a in atoms if i==j) for j in range(m)]
    labor=[]
    for t in range(n+1):
        labor.append(named('labor',sum(x*y for x,y in zip(p,e))))
        pp=[named('mass',sum(p[i]*P[i][j] for i in range(m))) for j in range(m)]
        if t==0 and cfg.get('stationary_labor',False):
            for i in range(m): add(p[i]==pp[i])
        p=pp
    D=b**3*(2+1/(1-beta)); H=D*(1+2*n); p=max(F(1,2),1-gamma)
    V=named('V',power(H,p)*power(beta,(1-p)*(n+1))/(p*(1-power(beta,1-p)))+
                 power(F(b),gamma)*beta**(n+1)/(1-beta))
    j=max([0]+[i for i,x in enumerate(M,1) if x<=n])
    rho=F(1,j) if j else 1+b
    tol=[None]
    partial=0
    for t in range(1,n+1):
        h=t-1
        partial+=power(4*V*power(H*beta**(-h),1+gamma)/(gamma*beta**h),F(1,2))
        tol.append(named('tol',beta**(-t)*(b*partial+4*D*rho)))
    def string():
        K=[K0]+[var('K') for _ in range(n)]
        R=[];W=[]
        for t in range(n+1):
            within(K[t])
            ratio=var('ratio');add(ratio*labor[t]==K[t],ratio>0)
            W.append(named('wage',(1-alpha)*A*power(ratio,alpha)))
            R.append(named('return',d+alpha*A*power(ratio,alpha-1)))
            within(R[t])
            for x in e: within(x*W[t])
            product=1
            for s in range(t,0,-1):
                product=product*beta*R[s];add(product<=b)
        sums=[0 for _ in range(n+1)]
        def visit(t,i,w,a):
            c=var('consumption')
            add(c>0)
            mu=power(c,-gamma)
            save=var('saving') if t<n else Z.RealVal(0)
            add(save>=0,c+save==R[t]*a+W[t]*e[i])
            if t<n:
                sums[t+1]+=w*save
                expected=sum(q*visit(t+1,j,w*q,save) for j,q in enumerate(P[i]) if q)
                gap=mu-beta*R[t+1]*expected
                add(gap>=0,gap*save==0)
            return mu
        for i,w,a in atoms: visit(0,i,w,a)
        for t in range(1,n+1):
            add(Z.Abs(K[t]-sums[t])<=tol[t])
        return K
    X=string()
    if 'r' in cfg:
        r=cfg['r'];assert 1<=r<=n
        Y=string()
        add(Z.Abs(X[r]-Y[r])>=F(1,k))
    else:
        last=-1
        for s,t in cfg['pairs']:
            assert last<s<t; last=t
            if t<=n: add(Z.Abs(X[s]-X[t])>=F(1,k))
    return solver

if __name__=='__main__':
    c=json.loads(Path(sys.argv[1]).read_text())
    s=build(c)
    if '--solve' in sys.argv:
        s.set(timeout=10000)
        ans=s.check()
        print(ans)
        if ans==Z.unknown: print(s.reason_unknown())
    else:
        print(s.to_smt2())
