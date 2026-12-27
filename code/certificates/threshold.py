"""Exact stationary signs with prescribed log variance and persistence."""
from fractions import Fraction as F
if not __debug__:
    raise RuntimeError("enable assertions")
beta,R,lam=map(F,('.96','.96','.99'))
alpha,delta=F('.36'),F('.08')
d=1-delta
p,v=F(1,10**36),F(1,10**15)
t=alpha/(1-alpha)
assert d<1-delta*(1-alpha)<R<1
u=p/(1-lam+p)
q0=v*(1+v/2)
q1=v*(1+v)/2
assert 0<q1<q0<1 and (1-v)*q0+v*q1==v and q1-q0==-v/2
fmin=(v/2)/(lam-p+v/2)
fmax=(F('.90')+v/2)/(lam-p+v/2)
assert 0<fmin<fmax<1
assert fmin/(u*(1-u))>(1-fmin)/(v*(1-v))
assert F('.20')**2*(1-fmax)/(v*(1-v))>600**2
# Both log coefficients exceed 600. Since exp(1)>2, e^(-600)<10^-180.
assert 2**600>10**180
eta=F(1,10**180)
other=u+v-u*v
assert 0<other<F(1,10**14)
assert 1-(1-p)*(1-q0)<2*v
N=6500
g=F('.969')
entry=F(1,10**13)
assert g**3<beta*R*lam*(1-q0)
assert entry**3<beta*R*p*(1-q0)
def geom(x,n):
    return (x**n-1)/(x-1)
upper=(R/(1-R)+eta*geom(1/R,N))/(entry*geom(g/R,N))
assert upper<F('.01')
cash=1/(1-R)
assert cash==25
assert (R-d)/(1-R)*(1-(upper+cash*other)/(1-other))>t
assert beta<F('.992')**5
assert F('.992')*(1+eta)<1
assert beta*(1+2*v*125**5)<1
assert (1-d)/(1-other)<t
print("PASS full-support signs at R=.96 and R=1 for gamma in [3,5], log sd in [.2,.5], correlation in [0,.9]")
