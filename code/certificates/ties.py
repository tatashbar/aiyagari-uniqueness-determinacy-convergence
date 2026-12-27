"""Rational drift and innovation margins on the exact spanning curve."""
from fractions import Fraction as Q
if not __debug__: raise RuntimeError("enable assertions")
R,d,alpha=Q(2),Q(1,2),Q(1,11)
e=[Q(1),Q(5,4),Q(1,2)]
h=[Q(1),Q(1),Q(3,4)]
p=[Q(1,2),Q(1,4),Q(1,4)]
P=[[Q(1,2),Q(1,2),0],[0,0,1],[1,0,0]]
q=[Q(i,44) for i in (1,3,6)]
dot=lambda x,y:sum(a*b for a,b in zip(x,y))
for i in range(3):
    assert sum(p[j]*P[j][i] for j in range(3))==p[i]
    assert R*h[i]-dot(P[i],h)==e[i]
    assert dot(P[i],[x*x for x in h])==dot(P[i],h)**2
    assert R*q[i]-dot(P[i],q)==1-h[i]
S=max(h)-dot(p,h)
assert S==Q(1,16)
assert alpha/(1-alpha)*dot(p,e)==(R-d)*S
assert S/(R-d)==Q(1,24)
r=(q[1]-q[0])/2
a=Q(1,2000)
lower=p[0]*r**2-4*a*r
upper=2*a*(S/(R-d)-S+Q(1,12)+2*a/3)
assert 0<upper<lower
print("lower, upper and strict gap", lower,upper,lower-upper)
print("PASS critical tie at gamma >= 1000 has a second price")
