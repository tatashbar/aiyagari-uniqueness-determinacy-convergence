"""Rational sufficient conditions for S, D and G in a full-support example."""
from fractions import Fraction as F
if not __debug__:raise RuntimeError("enable assertions")
alpha=F(1,2)
beta=F(1,10**12)
gamma=2
d=F(1,2)
c=alpha**gamma/2
epsilon=beta/c
eta=2*epsilon  # larger than sqrt(2)*epsilon
assert eta<F(1,4)
p=F(1,2)
b=eta/(1-eta)**2
H=4
u,v=H+F(1,4),H+F(3,4)
# Power mean <= harmonic mean, giving a lower bound on the gap.
gap=((u+v)/2-2*u*v/(u+v))/4
assert gap>0
D=(1-eta)**2*(1-epsilon)/(1-alpha*gap)
s=(1-alpha)/gamma-(1+p)*epsilon
assert D>1 and s>0
N=1/(s*alpha*(1-eta))
T=(epsilon*N+b*(1+p*N)+b*p*N)/(1-b)
comparison=(epsilon*N+T)*(1+1/(alpha*D*(D-1)))
assert comparison<F(1,10**5)
rho=(1-alpha)*p
u_star=alpha*(1-rho)
assert beta<d**(gamma-1)*(u_star**2/64)**gamma
print("Gap lower bound",gap)
print("D-1 exceeds 1/1000, comparison below 1/100000")
assert D-1>F(1,1000)
print("PASS joint conditions with partial depreciation and curvature two")
