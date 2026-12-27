"""Direct proof of the second alternating orbit. Run from this directory or by path.
Four.py supplies the exact normalized data and directed interval arithmetic.
The preconditioner is fixed. No numerical solve or external package is used.
"""
from four import I, Q, F, e, p, beta, band, det, mul

class Jet:
    """An interval and its derivatives in the two price coordinates."""
    def __init__(self,v,a=0,b=0):
        self.v=v if isinstance(v,I) else I(v)
        self.d=[x if isinstance(x,I) else I(x) for x in [a,b]]
    def __neg__(self):return Jet(-self.v,*[-t for t in self.d])
    def __add__(self,other):
        b=jet(other)
        return Jet(self.v+b.v,*[x+y for x,y in zip(self.d,b.d)])
    __radd__=__add__
    def __sub__(self,b):return self+(-jet(b))
    def __mul__(self,b):
        b=jet(b)
        return Jet(self.v*b.v,*[x*b.v+self.v*y for x,y in zip(self.d,b.d)])
    __rmul__=__mul__
    def inv(self):
        v=1/self.v
        return Jet(v,*[-v*v*t for t in self.d])
    def __truediv__(self,b):return self*jet(b).inv()
    def __pow__(self,n):
        if n<0:return self.inv()**(-n)
        if n==0:return Jet(1)
        v=self**(n//2)
        return v*v*self if n%2 else v*v
def jet(x):return x if isinstance(x,Jet) else Jet(x)
def equations(x,y):
    z=[Jet(x,1,0),Jet(y,0,1)]
    K=[v**414 for v in z]
    R=[v**(-411)/20 for v in z]
    G=[v**(-137)/5 for v in z]
    w=[v**3*137/20 for v in z]
    residual=K.copy()
    c=[[None]*4 for _ in range(2)]
    for t,i,h in [(0,0,3),(1,0,1),(1,2,3)]:
        D=g=Jet(1);n=d=Jet(0)
        for j in range(i,h+1):
            u=(t+j)%2
            if j>i:D=D/R[u];g=g*G[u]
            n=n+D*w[u]*e[j];d=d+D*g
        b=n/d;a=Jet(0)
        for j in range(i,h+1):
            u=(t+j)%2
            c[t][j]=b
            assert b.v.l>0
            a=R[u]*a+w[u]*e[j]-b
            if j<h:
                assert a.v.l>Q//4
                residual[1-u]=residual[1-u]-a*p
                b=b*G[1-u]
            else:
                # The present-value formula sets every terminal asset to zero.
                assert a.v.l<=0<=a.v.h
    slack=c[1][2]-G[1]*c[1][1]
    assert slack.v.l>6*Q//100000,slack.v
    for t in (0,1):
        # Age 3 occurs in phase 1-t; tomorrow's phase is t.
        ratio=R[t]*beta*((c[t][3]/c[t][0])**3*F(99,100)+(c[t][3]/(w[t]*e[3]))**3*F(1,100))
        assert ratio.v.h<Q//20,ratio.v
    K[0].v.inside('.98878768','.98878769')
    K[1].v.inside('1.52213800','1.52213801')
    (K[1]/K[0]).v.inside('1.53939822','1.53939823')
    print('K and ratio',K[0].v,K[1].v,(K[1]/K[0]).v,'extra reset slack',slack.v)
    return residual
x,y=map(F,('0.99997276450028590120','1.00101528782532138198'))
r=F(1,10**14)
B=[[I('.000830620314'),I('.000258726796')],[I('-.000985408577'),I('.001957041991')]]
assert det(B).l>0
def size(v):return max(abs(v.l),abs(v.h))
step=mul(B,[[v.v] for v in equations(I(x),I(y))])
err=max(size(v[0]) for v in step)
D=[v.d for v in equations(band(x-r,x+r),band(y-r,y+r))]
M=mul(B,D)
rows=max(sum(size(int(i==j)-v) for j,v in enumerate(row)) for i,row in enumerate(M))
assert err*10**17<Q and rows*1000<Q and det(D).l>0
print('Center displacement and derivative bounds',err/Q,rows/Q,'positive determinant',det(D))
print('PASS distinct second orbit, strict choices and positive index')
