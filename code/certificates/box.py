"""A stationary uniqueness certificate above logarithmic utility, without support truncation."""
from fractions import Fraction as F
if not __debug__: raise RuntimeError("Assertions required")
m,M,p=F('.11'),F(1),F('.75')
b,d,a,B,r=F('.2'),F('.1'),F(2,135),F('.3'),F('.25')
L=p*m+(1-p)*M
assert b*r*(m+r*B)**2 <= m**2 and r*B <= m
n=32
margins=[]
for k in range(n):
    l=d+(r-d)*k/n
    h=l+(r-d)/n
    assert M-B>0
    margins.append((m+l*B)**2-b*h*(h*B+M-B)**2)
assert min(margins)>0
lower=F('.193')
assert lower**2<b*r*p
margin=(1-p)*(r-d)*(lower*M-m)/(r+lower)-a*L/(1-a)
assert margin>0
print("minimum squared margin",min(margins),"high-price exclusion margin",margin)
print("PASS: infinite-support example")
