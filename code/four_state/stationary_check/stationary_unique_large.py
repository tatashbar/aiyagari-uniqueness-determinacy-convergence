#!/usr/bin/env python3
"""Exact global stationary uniqueness certificate for large period-two witness.
Only standard-library Fraction arithmetic. No discretization or floating-point
claims. Run without -O.
"""
from fractions import Fraction as F
from math import comb
if not __debug__:
    raise RuntimeError("Run without -O")

def solve(M,b):
    n=len(b); A=[list(row)+[v] for row,v in zip(M,b)]
    for i in range(n):
        p=next(j for j in range(i,n) if A[j][i])
        A[i],A[p]=A[p],A[i]; v=A[i][i]; A[i]=[x/v for x in A[i]]
        for j in range(n):
            if i!=j:
                v=A[j][i]; A[j]=[x-v*y for x,y in zip(A[j],A[i])]
    return [row[-1] for row in A]

def primitives():
    den=138; z=F(1001,1000); R0=F(1,20); g0=F(1,5)
    k=z**(3*den); w=[F(1),z**3]; R=[R0,R0*z**(3*(1-den))]
    G=[g0,g0*z**(1-den)]; beta=g0**3/R0
    p=F(99,397); piL=F(100,397)
    def calc(e):
        out=[]
        for s in [0,1]:
            fac=[F(1)]; pv=[F(1)]
            for i in [1,2,3]:
                t=(s+i)%2; fac.append(fac[-1]*G[t]); pv.append(pv[-1]/R[t])
            c0=sum(w[(s+i)%2]*e[i]*pv[i] for i in range(4))/sum(fac[i]*pv[i] for i in range(4))
            C=[c0*f for f in fac]; A=[F(0)]
            for i in range(4):
                t=(s+i)%2; A.append(R[t]*A[-1]+w[t]*e[i]-C[i])
            assert A[-1]==0
            out.append((A,C))
        K=[p*sum(out[(t-i)%2][0][i] for i in [1,2,3]) for t in [0,1]]
        L=p*sum(e[:3])+piL*e[3]
        return out,K,L
    M=[]
    for j in range(4):
        e=[F(int(i==j)) for i in range(4)]
        out,K,L=calc(e)
        M.append([K[1]-k*K[0],L-R0*(den-1)*K[0],out[0][1][0],out[0][0][1]])
    e=solve(list(map(list,zip(*M))),[F(0),F(0),F(1),F(1,5)])
    out,K,L=calc(e)
    assert K[1]==k*K[0] and L==R0*(den-1)*K[0]
    assert out[0][1][0]==1 and out[0][0][1]==F(1,5)
    return e,beta,F(1,den),p,piL

def trim(a):
    a=list(a)
    while len(a)>1 and not a[-1]: a.pop()
    return tuple(a)
def add(a,b):
    out=[F(0)]*max(len(a),len(b))
    for i,v in enumerate(a): out[i]+=v
    for i,v in enumerate(b): out[i]+=v
    return trim(out)
def sc(a,s): return trim([v*s for v in a])
def sub(a,b): return add(a,sc(b,F(-1)))
def mul(a,b):
    out=[F(0)]*(len(a)+len(b)-1)
    for i,v in enumerate(a):
        if v:
            for j,w in enumerate(b):
                if w: out[i+j]+=v*w
    return trim(out)
def pw(a,n):
    x=(F(1),)
    for _ in range(n): x=mul(x,a)
    return x
def mono(n,v=F(1)): return (F(0),)*n+(v,)
def ev(a,x):
    v=F(0)
    for c in reversed(a): v=v*x+c
    return v
def sign(x): return (x>0)-(x<0)
def variations(a,l,h):
    # Exact Descartes on (l,h), q=(l+h*x)/(1+x), x>0.
    d=len(a)-1; b=[F(0)]*(d+1)
    for i,c in enumerate(a):
        if not c: continue
        for j in range(i+1):
            v=c*comb(i,j)*l**(i-j)*h**j
            if not v: continue
            for k in range(d-i+1):
                b[j+k]+=v*comb(d-i,k)
    s=[sign(v) for v in b if v]
    return sum(x!=y for x,y in zip(s,s[1:]))
def stat_sign(a,l,h,s):
    assert sign(ev(a,l))==sign(ev(a,h))==s
    assert variations(a,l,h)==0

def radd(A,B):
    a,b=A;c,d=B
    return add(mul(a,d),mul(c,b)),mul(b,d)
def rscale(A,s): return sc(A[0],s),A[1]
def rsub(A,B):return radd(A,rscale(B,F(-1)))
def rq(A):return mul(A[0],mono(1)),A[1]

def partition(e,beta,mask,p,target):
    # A bit after age i=0,1,2 is a binding zero asset constraint.
    # Every saving block begins and ends at zero; c_i=q^j c_s.
    # R=q^3/beta; present-value block denominator polynomial D>0 for q>0.
    Q=mono(1); R=mono(3,1/beta)
    zero=((F(0),),(F(1),))
    y=[zero]*5; c=[None]*4
    s=0
    for t in range(4):
        if t!=3 and not (mask>>t)&1: continue
        n=t-s; N=(F(0),); D=(F(0),)
        for j in range(n+1):
            N=add(N,sc(pw(R,n-j),e[s+j]))
            D=add(D,mul(pw(Q,j),pw(R,n-j)))
        for j in range(n+1):
            c[s+j]=(mul(pw(Q,j),N),D)
        for k in range(1,n+1):
            top=(F(0),)
            for j in range(k):
                term=sub(sc(D,e[s+j]),mul(pw(Q,j),N))
                top=add(top,mul(pw(R,k-j),term))
            y[s+k]=(top,D)
        # y[t+1] is zero by the present-value budget.
        s=t+1
    S=zero
    for j in [1,2,3]: S=radd(S,y[j])
    eq=rsub(rscale(S,p),((target,),(F(1),)))[0]
    slack=[rsub(c[j+1],rq(c[j])) for j in [0,1,2]]
    return eq,y,c,slack

def main():
    e,beta,alpha,p,piL=primitives(); L=p*sum(e[:3])+piL*e[3]
    target=alpha*L/(1-alpha)
    assert beta==F(4,25) and alpha==F(1,138)
    lower=[F(6,5),F(2378,10000),F(1889,10000),F(855,1000000)]
    upper=[F(6,5),F(2379,10000),F(189,1000),F(856,1000000)]
    assert e[0]==F(6,5) and all(lower[i]<e[i]<upper[i] for i in [1,2,3])
    assert target>0
    # At deterministic i->i+1, Euler lower bounds on y' from y>=0.
    # Each lower bound R(q*z_i-z_next)_+/(R+q) is nondecreasing
    # in R: R/(R+q) and q*z_i-z_next both increase.
    r=F(3,50); qlo=F(212,1000); qmax=F(213,1000)
    assert qlo**3<beta*r<qmax**3
    lb=lambda i:r*(qlo*lower[i]-upper[i+1])/(r+qlo)
    assert lb(0)>0 and lb(2)>0
    assert p*(lb(0)+lb(2))>target
    # Hence every stationary clearing R<r. Uniform support from y'<=R(y+z).
    U=F(77,1000)
    assert r*e[0]/(1-r)<U
    H0=r*(U+upper[3]); H1=r*(H0+upper[0]); H2=r*(H1+upper[1])
    M=F(134,10000)
    assert max(r*(H2+upper[2]),r*(U+upper[3]))+upper[3]<M
    # At L, zero saving is preferred by strict Euler/KKT using feasible
    # consume-wages utility bounds on c at zero in successor states.
    cH=F(12,1000); cL=F(76,100000)
    V_H=lower[0]**-2+beta*lower[1]**-2+beta**2*lower[2]**-2+beta**3*lower[3]**-2/(1-beta)
    assert cH**2*V_H<1 and cL**2<(1-beta)*lower[3]**2
    assert beta*r*(F(99,100)/cH**3+F(1,100)/cL**3)<M**-3
    # Thus L always resets at stationary clearing prices. H0 inherited
    # wealth always zero; all other states form a deterministic spell.
    b0=(F(184911,1000000),F(184912,1000000))
    b2=(F(211141,1000000),F(211142,1000000))
    survivors=[]
    for mask in range(8):
        eq,y,c,slack=partition(e,beta,mask,p,target)
        if mask in [0,2]:
            l,h=b0 if mask==0 else b2
            # Exactly one root in bracket, and no roots outside. This is
            # checked directly by exact transformed polynomial signs.
            assert variations(eq,F(0),l)==0, (mask,'left',variations(eq,F(0),l))
            assert variations(eq,h,qmax)==0, (mask,'right',variations(eq,h,qmax))
            assert sign(ev(eq,l))*sign(ev(eq,h))==-1 and variations(eq,l,h)==1
            if mask==0:
                for j in [1,2,3]: stat_sign(y[j][0],l,h,1)
                # No interior zero constraints; all consumptions positive.
                for j in range(4): stat_sign(c[j][0],l,h,1)
                # Root-specific successor consumption and bracket checks;
                # avoid using optimality of candidate in existence KKT.
                assert h**3/beta<r and e[3]>cL
                stat_sign(sub(c[0][0],sc(c[0][1],cH)),l,h,1)
                survivors.append(mask)
            else:
                # H1->H2 zero-asset KKT would require c2>=q*c1.
                stat_sign(slack[1][0],l,h,-1)
            print('mask',mask,'one isolated clearing root',l,h,'feasible' if mask==0 else 'violates reset KKT')
        else:
            assert variations(eq,F(0),qmax)==0, (mask,'global',variations(eq,F(0),qmax))
            print('mask',mask,'no clearing roots')
    assert survivors==[0]
    print('EXACT global at-most-one stationary clearing price; one feasible spell root.')
    print('Existence: at isolated mask-0 root, L cash bound and strict terminal KKT apply; Euler, positivity and bounded wealth certify unrestricted infinite-horizon optimality.')
    print('Unique stationary joint law: L sets assets zero, the finite deterministic spell and stationary chain fix all phase assets.')
    print('STATIONARY UNIQUENESS CERTIFICATE PASSED')

if __name__=='__main__': main()
