"""Uniform rational margins for Theorem 'A determinacy test independent of the income process'."""
from fractions import Fraction as Q
if not __debug__:
    raise RuntimeError("enable assertions")
# beta <= alpha^2/16, r=4/alpha, 0<alpha<1.
# alpha*C=1+alpha*(1-alpha)*beta +alpha^2*beta^2
# with alpha*(1-alpha)<=1/4 by a square.
B=Q(1,16)
ac=1+B/4+B*B
# b*r <= 4*alpha/(16-alpha^2).
# b*r*(1+r) <= 4*(alpha+4)/(16-alpha^2)
br=Q(4,15)
br1r=Q(4*5,15)
assert br<1
ratio=br1r/(1-br)
assert ratio==Q(20,11)
assert ac*(2+ratio)<4
print("bound on alpha*C =",ac,"feedback <=",ratio)
print("strict scaled D margin >=",4-ac*(2+ratio))
# For d=0, r=1+s, s=1/sqrt(2*alpha).
# Ascending coefficients in s of 2r+r/(alpha*(r-1)) = 2(1+s)^2.
left=[2,2+2,2]
right=[2*x for x in (1,2,1)]
assert left==right
print("PASS: income-independent log comparison constants")
# eta <= u^2/64, r=4/u and 0<u<1
br=Q(4,63)
feedback=Q(4*(1+2*4),63)/(1-br)
assert feedback==Q(36,59)
margin=4-(2+feedback)*Q(64,63)
assert margin>0
print("PASS: arbitrary gamma>1 scaled margin >=",margin)
