"""Independent derivative and root-count check, using rational dual numbers.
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

A=F(1968,348743)
B=F(1163,10000)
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
assert columns[5][5]==F(217041681,1743715000)
J=[[columns[j][i]-columns[5][i]*columns[j][5]/columns[5][5]
    for j in range(5)] for i in range(5)]
assert J[1][2]==-F(1,8) and J[1][1]==-F(1,6) and J[2][1]==F(1,6)

# Newton identities from traces of matrix powers.
def multiply(L,R):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*R)] for row in L]
power=J
coeff=[F(1)]
traces=[]
for n in range(1,6):
    traces.append(sum(power[i][i] for i in range(5)))
    coeff.append(-sum(x*y for x,y in zip(reversed(coeff),traces))/n)
    power=multiply(power,J)
assert coeff[-1]==F(410205,578777816) and coeff[1]==F(5687855,144694454)
print("Characteristic coefficients (descending powers):",coeff)

# z=(1+s)/(1-s) sends the left half-plane to the unit disk.
# Routh array for (1-s)^5 p((1+s)/(1-s)), descending powers.
q=[F(0)]*6
for i,c in enumerate(coeff):
    row=[c]
    for j in range(5):
        sign=-1 if j<i else 1
        row=[x+sign*y for x,y in zip(row+[0],[0]+row)]
    q=[x+y for x,y in zip(q,row)]
q.reverse()
rows=[q[::2],q[1::2]]
for j in range(4):
    a,b=rows[-2:]
    assert b[0]!=0
    rows.append([a[k]-b[k]*a[0]/b[0] for k in (1,2)]+[F(0)])
pivots=[r[0] for r in rows]
assert all(pivots)
assert sum(x*y<0 for x,y in zip(pivots,pivots[1:]))==1
assert sum(coeff)<0
print("Routh first-column signs:", ["+" if p>0 else "-" for p in pivots])
print("PASS: four roots inside the unit disk and one positive real root above one.")
