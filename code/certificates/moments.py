"""Outward intervals for moment matching. Python standard library only."""
from fractions import Fraction as F
from unique import I,q,O,Z,S
if not __debug__: raise RuntimeError("Assertions must be enabled.")
latent={
10:[98958,71594,16883,-44276,-88523,-98958,-71594,-16883,44276,88523],
24:[99819,94860,83437,66327,44698,20022,-6018,-31648,-55121,-74838,-89454,-97975,
    -99819,-94860,-83437,-66327,-44698,-20022,6018,31648,55121,74838,89454,97975]}
# target standard deviation and correlation in hundredths, centers in millionths
rows=[
(20,0,439678,656708),(20,30,1030576,776534),(20,60,1030576,894766),(20,90,1030576,984983),
(40,0,824815,648876),(40,30,1933357,772777),(40,60,1933357,893634),(40,90,1933357,985270),
(21,0,460615,656437),(21,30,1079652,776404),(21,59,1079652,891359),(24,90,1224756,985023),
(43,0,875492,647275),(43,28,2052152,761922),(44,58,2090681,886415),(49,89,2275157,982687)]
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
def check(s,r,b,p):
    N=24 if r else 10
    z=latent[N]
    assert sum(z)==0 and max(map(abs,z))<100000
    x=[[25*z[i]-24*z[(i+j)%N] for j in moves] for i in range(N)]
    assert len(set(sum(x,[])))==3*N
    def logs(B):
        v=[[O+B*q(a,2400000) for a in row] for row in x]
        assert all(q(38,100).u<y.l and y.u<q(162,100).l for row in v for y in row)
        return [[logbound(y) for y in row] for row in v]
    bl,bu=q(b-500,10**6),q(b+500,10**6)
    pl,pu=q(p-10000,10**6),q(p+10000,10**6)
    assert 0<pl.l<pu.u<S and 0<bl.l<bu.u<q(23,10).l
    for side,B in [(-1,bl),(1,bu)]:
        a=logs(B)
        def raw(h):
            w=weights(h)
            return (sum((dot(v,w) for v in a),Z)/q(N),
                    sum((dot([t*t for t in v],w) for v in a),Z)/q(N))
        # Both raw moments are affine in p.
        m,v=map(lambda t:hull(*t),zip(raw(pl),raw(pu)))
        margin=q(side)*(v-m*m-q(s*s,10000))
        assert margin.l>0, (s,r,side,margin)
    for side,h in [(-1,pl),(1,pu)]:
        w=weights(h)
        for l in range(4):
            a=logs(I(q(b-500+l*250,10**6).l,q(b-250+l*250,10**6).u))
            future=[dot(v,w) for v in a]
            m=sum(future,Z)/q(N)
            cov=sum((dot([t*future[(i+j)%N] for t,j in zip(v,moves)],w)
                      for i,v in enumerate(a)),Z)/q(N)-m*m
            var=sum((dot([t*t for t in v],w) for v in a),Z)/q(N)-m*m
            margin=q(side)*(cov-q(r,100)*var)
            assert margin.l>0,(s,r,side,margin)
    print("PASS: targets",s,r,"/100; states",3*N,"; centers",b,p,"/10^6")
if __name__=="__main__":
    for row in rows: check(*row)
    assert F(9,16)/(F(25,24)-F(23,25))==F(675,146)>F(23,10)
    print("PASS: 16 exact moment matches by opposite-face signs and critical slack")
