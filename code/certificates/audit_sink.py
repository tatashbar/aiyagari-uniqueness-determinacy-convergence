"""Independent derivative and matrix-power check, using rational dual numbers.
This file has no dependency on the transition certificate or any logged output.
"""
from fractions import Fraction as F
if not __debug__:
    raise RuntimeError("Enable assertions")

class Dual:
    def __init__(self,x,t=0):
        self.x,self.t=F(x),F(t)
    def __add__(self,y):
        return Dual(self.x+y.x, self.t+y.t)
    def __sub__(self,y):
        return Dual(self.x-y.x, self.t-y.t)
    def __mul__(self,y):
        return Dual(self.x*y.x, self.x*y.t+self.t*y.x)
    def __truediv__(self,y):
        return Dual(self.x/y.x,(self.t*y.x-self.x*y.t)/(y.x*y.x))
    def unit_power(self,k):
        assert self.x==1
        return Dual(1,k*self.t)

A=F(656,99581)
B=F(1,20)
S=F(41,1000)
Y=[Dual(F(k,8000)) for k in [8004,2003,819,45]]
one,zero=Dual(1),Dual(0)
def evaluate(column):
    X=[Dual(x,int(i==column)) for i,x in enumerate((1,F(1,2000),F(1,2000),1,1,1))]
    a=[zero,X[1],X[2]]
    k=[X[0]]+X[3:]
    w=[v.unit_power(A) for v in k]
    r=[Dual(F(1,100))+Dual(F(6,25))*v.unit_power(A-1) for v in k]
    s=[]
    for i in range(3):
        # Differentiate the entire discounted spending ratio directly.
        m=a[i]*r[0]+w[0]*Y[i]
        pv=m
        cost=one
        disc=growth=one
        for j in range(1,4-i):
            disc=disc/r[j]
            growth=growth*(Dual(4)*r[j]).unit_power(B)/Dual(4)
            pv=pv+w[j]*Y[i+j]*disc
            cost=cost+growth*disc
        s.append(m-pv/cost)
    gap=sum(s,zero)-Dual(S)*k[1]
    assert gap.x==0 and [v.x for v in s]==[F(1,2000),F(1,2000),F(1,25)]
    return [z.t for z in (k[1],s[0],s[1],k[2],k[3],gap)]
columns=[evaluate(i) for i in range(6)]
assert columns[5][5]!=0
print("Clearing slope in third future capital",columns[5][5])
J=[[columns[j][i]-columns[5][i]*columns[j][5]/columns[5][5]
    for j in range(5)] for i in range(5)]
assert J[1][2]==-F(1,8) and J[1][1]==-F(1,6) and J[2][1]==F(1,6)

# Row norm of a power of the Jacobian.
def multiply(L,R):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*R)] for row in L]
power=J
for n in range(1,65):
    bound=max(sum(map(abs,row)) for row in power)
    if bound<F(1,2):
        break
    power=multiply(power,J)
assert bound<F(1,2)
print("Infinity norm of J^"+str(n)+" below 1/2")
# Recompute stationary demand in fixed wage units as a function of gross R.
gross=Dual(F(1,4),1)
g=(Dual(4)*gross).unit_power(B)/Dual(4)
def sequence(base):
    terms=[one]
    for i in range(3): terms.append(terms[-1]*base)
    return terms
rr=sequence(gross); gg=sequence(g)
c0=sum((Y[j]*rr[3-j] for j in range(4)),zero)/sum((gg[j]*rr[3-j] for j in range(4)),zero)
assets=[zero]
for j in range(4):
    assets.append(gross*assets[-1]+Y[j]-gg[j]*c0)
assert assets[-1].x==0 and assets[-1].t==0
assert all(x.x>0 for x in assets[1:4])
YZ=Dual(F(1,4))
assert g.x*gg[-1].x*c0.x<YZ.x and g.x*YZ.x<c0.x
target=Dual(A/(1-A))*(sum(Y,zero)+YZ/Dual(2))
assert target.x==F('.00984')
gap=(gross-Dual(F('.01')))*sum(assets,zero)-target
assert gap.x==0 and gap.t<0
print('Stationary residual derivative',gap.t)
print("PASS: strict local sink, negative stationary derivative and strict resets")
