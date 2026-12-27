"""Exact checks of strict constants and initial budgets. Python standard library only."""
from fractions import Fraction as F
if not __debug__: raise RuntimeError('run without -O')
a=F(1,10); beta=F(1,1000); p=F(99,100)
low=F('.0001'); high=F('99.9901')
assert p*low+(1-p)*high==1
ell=(1-a)*low/a
Q=(p-ell)/(1+beta*p)
M=1/(p*p*(1-beta)**2)
U=ell/p+(1-p)*M*(1+ell)/Q+beta*M/Q
V=beta*(M*(1+1/a)+ell/p+(1-p)*M*(1+ell))
assert Q>0 and V<1 and 2*a/Q+2*U/(1-V)<1
print("PASS risky log sufficient test with exact coefficient",2*a/Q+2*U/(1-V))

P=[[F('0.5'),F('0.5'),0],[0,0,1],[1,0,0]]
pi=[F('0.5'),F('.25'),F('.25')]
h=[F(1),F(1),F(3,2)]
e=[F(1),F('0.5'),F(2)]
dot=lambda x,y:sum(a*b for a,b in zip(x,y))
assert [dot(pi,col) for col in zip(*P)]==pi
assert all(2*h[i]==e[i]+dot(P[i],h) for i in range(3))
assert all(dot(row,h)**2==dot(row,[x*x for x in h]) for row in P)
assert F('1.5')*(max(h)-dot(pi,h))/dot(pi,e)==F('.5')
print("PASS three-state critical capital share 1/3")

a=F(1968,348743); C=F('.24')*(1-a)/a
mass=[F(i,2000) for i in (82,82,82,82,81,80)]
Y=[F(k,8000) for k in (8004,2003,819,45)]
asset=[F(0),F(1,2000),F(1,2000),F(1,25)]
res=[]
for t in range(6):
    res.append(C*mass[t]-sum(Y[t-j] if 0<=t-j<=3 else F('.05') for j in range(-2,3)))
    total=sum(asset[t-j] for j in range(-2,3) if 0<=t-j<=3)
    assert total+(F('.04') if t==0 else 0)==mass[t]
assert res[:4]==list(map(F,('.280625','.325','.325','1.2755')))
assert all(F('1.45')<z<F('1.49') for z in res[4:])
for j in range(-2,3):
    cons=[F(1,4**(t-j)) if 0<=t-j<=3 else F('.05') for t in range(6)]
    for t in range(5):
        if 0<=t-j<3: assert cons[t+1]==cons[t]/4
        else: assert cons[t+1]>cons[t]/4
res[0]+=F('.25')*F('.04')
assert all(res[i]/4<res[i+1] for i in range(4))
assert res[4]/F('.5')/4<F('1.16')
print("PASS temporary earnings, budgets and prefix resets")
lo,hi=F('.14'),F('1.2')
mn,mx=F('.999'),F('1.001')
# 1 < (C q / L)^a < 1.03, via a < 1/170.
assert 42<C<43 and 1<C*lo/mx and C*hi/mn<F('1.03')**170 and a<F(1,170)
assert F('.01')+F('.24')*F('1.03')*mx/(C*lo)<F('.053')
# 4R > .04, b < 1/72, so g > .238
assert F('.01357')<F(1,72) and (4*F('.238'))**72<F('.04')
assert F('10.006')*F('1.03')+12*F('.053')<12
assert F('.31')+12*F('.053')<1 and F('.516')+12*F('.053')<4*F('1.16')
assert F('.01')+F('.238')*(1-F('.014'))>F('.24')
assert F('.501')*F('1.7')*F('.25')*F('1.03')*a/lo<F('.01')
assert lo*(F('.053')+F('.25'))<F('.499')*(F('1.7')*F('.238')-F('.309'))
assert hi*(F('.01')+F('.238'))>F('.501')*(F('3.1')*F('.25')-F('.3'))
assert F('.01')*hi+mx*F('1.03')/(1-a)<hi
assert (F('.499')*(F('1.7')*F('.238')-F('.3'))-F('.24')*mx/C)/(F('.01')+F('.238'))>F('.18')
print("PASS core bounds, endpoint margins, derivative bounds and eventual entry")

