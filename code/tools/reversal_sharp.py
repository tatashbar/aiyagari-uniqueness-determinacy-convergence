"""Exact algebraic checks for the uniform obstruction to the zero-endpoint run test."""
from fractions import Fraction as F
import math
import sympy as s
if not __debug__:
    raise RuntimeError("enable assertions")
u,w=s.symbols('u w')
M=(w-1)/u
D=u*(w+1)/(2*(w-1))-1
lhs=(u*D/4+2*(1-1/M))/(1+1/M)
der=s.diff(lhs,u)+s.diff(lhs,w)*w-w/(w-1)+1/u
p=(u**3-2*u**2+12*u+16)*w+(2*u-8)*w**2-u**3-6*u**2-14*u-8
fac=(u*w-w+1)*p/(8*u*(w-1)*(u+w-1)**2)
assert s.cancel(der-fac)==0
par=s.series(p.subs(w,s.exp(u)),u,0,8).removeO()
assert par.as_poly(u).terms()==[((7,),F(98,5040)),((6,),F(20,720))]
assert s.cancel(s.diff(D,u,2)+2*w*s.diff(D,u,w)+w*w*s.diff(D,w,2)+w*s.diff(D,w) - 2*w*D/(w-1)**2)==0
def exp_upper(x,N=8):
    return sum(x**k/math.factorial(k) for k in range(N))+x**N/math.factorial(N)/(1-x/(N+1))
assert exp_upper(F(1))<F(11,4)
assert exp_upper(F(5,9))<F(7,4)
assert F(7,4)**2<F(25,8)
print("PASS derivative and Taylor checks in the uniform run comparison")
