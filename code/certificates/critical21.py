"""Exact comparison of scaled means on the spanned critical curve."""
from fractions import Fraction as F
if not __debug__:raise RuntimeError("enable assertions")
R,d,H,b=F(5,2),F(1,1000),F(1),F(599,1000)
h=[H,H,H-b]
p=[F(1,2),F(1,4),F(1,4)]
P=[[F(1,2),F(1,2),0],[0,0,1],[1,0,0]]
def E(u,v):return sum(x*y for x,y in zip(u,v))
e=[R*x-E(row,h) for x,row in zip(h,P)]
assert min(e)>0
S=H-E(p,h)
t=(R-d)*S/E(p,e)
D=b/(R**2+(R+1)/2)
q0=D/(2*(R-1))
q=[q0,q0+D,R*(q0+D)]
for i,row in enumerate(P):
    assert sum(p[j]*P[j][i] for j in range(3))==p[i]
    assert all(h[j]==E(row,h) for j in range(3) if row[j])
    assert R*q[i]-E(row,q)==H-h[i]
c=1/(R*21)
A=E(P[0],q)-q[0]-c
assert A==D/2-c and A>0
L=[A,2*A,2*A+2*D-c]
assert E(P[1],q)-q[1]==2*D
margin=E(p,L)-S/(R-d)
assert margin>0
print('e',e,'alpha',t/(1+t),'minimum mean excess',margin)
print('PASS strict reversal for gamma >= 21')
