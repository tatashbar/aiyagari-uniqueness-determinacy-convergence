"""Rational constants behind the stationary algebraic-decision obstruction."""
from fractions import Fraction as F
if not __debug__:
    raise RuntimeError("Run without -O")

y = [F(i,8000) for i in (8004,2003,819,45,2000)]
a = F(656,99581)
t = F('.00984')
d = F('.01')
eps = F(1,10**6)
assert a/(1-a)*(sum(y[:4])+y[4]/2) == t
assert F('.99')**1000 < F('.01')
for i,R,g in [(2,F('.6'),F('.247')),(0,F('.06'),F('.34'))]:
    assert (R-d)*(g*(y[i]-eps)-y[i+1]-eps)/(R+g)>t
v=F('.35')
cash=sum((y[i]+eps)*F('.6')**(3-i) for i in range(4))
floor=min((y[i]-eps)/v**i for i in range(4))
assert cash<F('.374')
assert v*F('.374')<F('.131')<floor
assert v*F('.374')<y[4]-eps
assert v*(y[4]+eps)<floor
print("PASS reset cash and consumption bounds:",cash,floor)
R=F('.06')
upper=sum(y[i]*R**(3-i) for i in range(4))/v**3
dupper=sum((3-i)*y[i]*R**(2-i) for i in range(3))/v**3
assert upper<F('.301') and dupper<F('3.35')
assert all(y[i]-F('.301')*v**i > z for i,z in enumerate(map(F,('.69','.14','.06'))))
assert F('.69')-(R-d)*F('3.35')*(1+R+v+R*R+v*R+v*v)>0
assert (R*R*y[1]+R*y[2]+y[3])/v**2<y[1] and (R*y[2]+y[3])/v<y[2]
assert R*F('1.1')+max(y)+eps<F('1.1') and v*(F('.251')+R*F('1.1'))<floor
print("PASS increasing branch, uniform limiting estimates")
R=v=F('.25')
den=sum(v**i*R**(3-i) for i in range(4))
c=sum(y[i]*R**(3-i) for i in range(4))/den
cp=sum((3-i)*(y[i]-c*v**i)*R**(2-i) for i in range(3))/den
b=db=s=ds=0
for i in range(3):
    db=b+R*db-v**i*cp
    b=R*b+y[i]-v**i*c
    assert b>0
    s+=b
    ds+=db
assert c==1 and cp==F(257,400) and (R-d)*s==t
assert s+(R-d)*ds==-F(87577,400000)
print("PASS decreasing branch, exact limiting derivative",s+(R-d)*ds)

# Eventual and full-orbit comparison bounds at v=.35.
assert F('.992')**1000 < d and F('.35')*F('.992')>F('.347')
assert a<F(1,150)
assert F('.99')**150<F('.23') and F('1.005')**150>2
assert F('.357')*F('.23')/F('.99')+t < F('.347')*(y[0]-eps)-(y[1]+eps)
assert d*2+(sum(y[:4])+y[4]/2)*F('1.005')/(1-a)<2
assert d+t*F('1.005')/F('.23')<F('.053')
assert F('.053')*F('1.1')+F('1.006')<F('1.1')
assert (y[0]+eps)*F('1.005')<F('1.006')
assert F('.99')*floor>F('.129')
assert F('.35')*((y[4]+eps)*F('1.005')+F('.053')*F('1.1'))<F('.129')
assert (y[2]+eps)*F('1.005')+F('.053')*F('1.1')<F('.162')
assert (y[3]+eps)*F('1.005')<F('.0057')
assert F('.0057')+F('.053')*F('.162')<F('.0412')*F('.347')
for k in range(3):
    assert (y[k]-eps)*F('.99')-F('.0412')/F('.347')**(2-k)>(F('.6') if k==0 else 0)
assert d+t*F('1.005')/F('.6')<F('.027')
assert t*F('1.005')/F('.6')**2<F('.03')
assert a*F('1.005')/F('.6')<F('.012')
assert F('.001')*F('.35')/F('.6')<F('.0006')
assert F('1.001')**1000>2
A=list(map(F,['0','1.1','.31','.12']))
B=list(map(F,['.013','.037','.011','.004']))
for i in range(4):
    assert F('.012')*(y[i]+eps)+F('.03')*A[i] < B[i]
    assert F('1.005')*(y[i]+eps)+F('.027')*A[i] < (A[i+1] if i<3 else F('1.1'))
C=B.copy()
for i in range(2,-1,-1):
    C[i]=(F('1.001')*(C[i+1]+F('.027')*B[i])+F('.0006')*F('1.1'))/F('.347')
assert C[2]<F('.015') and C[1]<F('.049') and C[0]<F('.15')
T=total=0
for i in range(3):
    T=F('.027')*T+B[i]+C[i]
    total+=T
assert total<F('.31')
print("PASS global convergence bounds, aggregate coefficient",total)
