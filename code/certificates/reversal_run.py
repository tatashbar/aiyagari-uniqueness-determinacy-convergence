"""Critical reversal, exact rational inequalities on the limiting first moments."""
from fractions import Fraction as F
if not __debug__:
    raise RuntimeError("Run with assertions enabled")
R=F(5,2)
d=F(1,1000)
Q=F(599,1000)
D=Q/(R*R+(R+1)/2)
c=1/(21*R)
A=D/2-c
assert R*(1-Q)>1
assert A+(2*A+2*D-c)/4-Q/(4*(R-d))==F(5381,15993600)
print("Three-label strict gap at 21",F(5381,15993600))
R=F(101,100)
d=F(1,100)
f=F(99,100)
k=9
n=2*k
gamma=5
Q=[F(0) if i<=k else f*(1-R**(i-n-1)) for i in range(n+1)]
Q[2]=F(1,10**6)
h=[1-q for q in Q]
assert h[0]==h[1]==max(h)==1
e=[R*h[i]-h[(i+1)%(n+1)] for i in range(n+1)]
assert min(e)>0 and e[0]!=e[1]
L=(sum(e)+e[0])/(n+2)
S=sum(Q)/(n+2)
assert L==(R-1)*(1-S)
t=(R-d)*S/L
assert t>0 and 0<t/(1+t)<1
a=(R-1)/(R*gamma)
b=sum(R**(n-i)*((i-1)*a-Q[i]) for i in range(1,n+1))/sum(R**i for i in range(n))
x=total=F(0)
for i in range(1,n+1):
    total+=x
    x=R*x-Q[i]-b+(i-1)*a
assert x==0
gap=total-sum(Q)/(R-d)
assert gap>F(1,250)
print("Nineteen-label run gap at 5",gap)
print("Critical share",t/(1+t))
