"""Reproduce the additional annual comparison in Papers II and III.
Uses the outward arithmetic and moment construction of Paper III.
No external dependencies. All assertions must remain enabled.
"""
from fractions import Fraction as F
if not __debug__: raise RuntimeError("Enable assertions")
S=10**24

class I:
    __slots__=('l','u')
    def __init__(self,l,u):
        assert l<=u
        self.l,self.u=l,u
    def __add__(a,b):
        return I(a.l+b.l,a.u+b.u)
    def __sub__(a,b):
        return I(a.l-b.u,a.u-b.l)
    def __mul__(a,b):
        if a.l>=0 and b.l>=0:
            return I(a.l*b.l//S,-((-a.u*b.u)//S))
        v=(a.l*b.l,a.l*b.u,a.u*b.l,a.u*b.u)
        return I(min(v)//S,-((-max(v))//S))
    def __truediv__(a,b):
        assert b.l>0
        return I(a.l*S//(b.u if a.l>=0 else b.l),-((-a.u*S)//(b.l if a.u>=0 else b.u)))
    def __repr__(a):
        return '[%d,%d]/10^24'%(a.l,a.u)
def q(n,d=1): return I(n*S//d,-((-n*S)//d))
def band(l,u): return I(q(l).l,q(u).u)
Z,O,T=q(0),q(1),q(2)

latent={
10:[98958,71594,16883,-44276,-88523,-98958,-71594,-16883,44276,88523],
24:[99819,94860,83437,66327,44698,20022,-6018,-31648,-55121,-74838,-89454,-97975,
    -99819,-94860,-83437,-66327,-44698,-20022,6018,31648,55121,74838,89454,97975]}
def logbound(x):
    y=(x-O)/(x+O)
    assert max(abs(y.l),abs(y.u))<=S//2
    z=y*y; v=Z
    for j in reversed(range(45)): v=q(1,2*j+1)+z*v
    assert F(2,2**91*91)*F(4,3)<F(1,S)
    return q(2)*y*v+I(-1,1)
def hull(a,b): return I(min(a.l,b.l), max(a.u,b.u))
def dot(x,y): return sum((a*b for a,b in zip(x,y)),Z)
moves=(-1,0,1)
def weights(p): return [q(99,100)*(O-p),q(1,100),q(99,100)*p]
def check():
    b,p = 1044020,956893
    sigma=logbound(q(3,2))/q(2)
    target=sigma*sigma
    rho=q(4,5)
    margins=[]

    N=24
    z=latent[N]
    assert sum(z)==0 and max(map(abs,z))<100000
    x=[[25*z[i]-24*z[(i+j)%N] for j in moves] for i in range(N)]
    assert len(set(sum(x,[])))==3*N
    def logs(B):
        v=[[O+B*q(a,2400000) for a in row] for row in x]
        assert all(q(718,1000).u<y.l and y.u<q(1282,1000).l for row in v for y in row)
        return [[logbound(y) for y in row] for row in v]
    bl,bu=q(b-500,10**6),q(b+500,10**6)
    pl,pu=q(p-10000,10**6),q(p+10000,10**6)
    assert 0<pl.l<pu.u<S and 0<bl.l<bu.u<q(1045,1000).l
    for side,B in [(-1,bl),(1,bu)]:
        a=logs(B)
        def raw(h):
            w=weights(h)
            return (sum((dot(v,w) for v in a),Z)/q(N),
                    sum((dot([t*t for t in v],w) for v in a),Z)/q(N))
        # Both raw moments are affine in p.
        m,v=map(lambda t:hull(*t),zip(raw(pl),raw(pu)))
        margin=q(side)*(v-m*m-target)
        assert margin.l>0, (side,margin)
        margins.append(margin.l)
    for side,h in [(-1,pl),(1,pu)]:
        w=weights(h)
        for l in range(4):
            a=logs(I(q(b-500+l*250,10**6).l,q(b-250+l*250,10**6).u))
            future=[dot(v,w) for v in a]
            m=sum(future,Z)/q(N)
            cov=sum((dot([t*future[(i+j)%N] for t,j in zip(v,moves)],w)
                      for i,v in enumerate(a)),Z)/q(N)-m*m
            var=sum((dot([t*t for t in v],w) for v in a),Z)/q(N)-m*m
            margin=q(side)*(cov-rho*var)
            assert margin.l>0,(side,margin)
            margins.append(margin.l)

    assert F(9,16)/(F(25,24)-F(23,25))==F(675,146)>F(1045,1000)+1
    assert min(margins[:2])*25000>S and min(margins[2:])*10000>13*S
    print("PASS. 72 distinct earnings in (0.718,1.282).")
    print("Target log standard deviation log(3/2)/2, autocorrelation 4/5.")
    print("Lower bounds on signed residuals, by face, scaled by",S)
    print("B faces:",margins[:2])
    print("p faces (4 subintervals each):",margins[2:6],margins[6:])
    print("PASS. Wealth slack exceeds one wage unit.")
if __name__=="__main__": check()
