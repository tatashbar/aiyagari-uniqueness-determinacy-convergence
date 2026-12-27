"""Rational joint test with the worst late share over d in [0,1]."""
from fractions import Fraction as F
if not __debug__: raise RuntimeError("Use assertions.")
alpha=F(1,10); beta=F(1,1000); p=F(99,100); low=F(1,10000)
assert p*low+(1-p)*F('99.9901')==1
ell=(1-alpha)*low/alpha
Q=(p-ell)/(1+beta*p)
M=1/(p*p*(1-beta)**2)
J=ell/p+(1-p)*M*(1+ell)
W=(1+beta)*J+beta*M
V=beta*(M*(1+1/alpha)+J)
r=6
b=alpha+(1-alpha)*beta
s=(1-alpha)**2*beta
assert Q>0 and V*r<1 and b<1
D=2/(Q*r)+1/(2*Q*(r-1))+2*W/(Q*(1-V*r))*(1+F(r,r-1))
G=2*b/Q+2*s/(Q*(1-b))+2*W/(Q*(1-V))*(1+1/(1-b))
assert D<1 and G<1
print('PASS upper bounds for all positive depreciation rates',D,G)
