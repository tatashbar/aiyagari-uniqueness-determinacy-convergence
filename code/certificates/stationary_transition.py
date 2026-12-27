"""Rational margins for the five-state stationary-labor transition proof.
No floating-point arithmetic, equilibrium approximations or nonlinear solvers.
"""
from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise RuntimeError("Run with assertions on.")
p=F(1,10**8); tau=F(1,4); d=F('.01')
m=(1-F('1.5')*p)/2
h=F('.8')+F('6.896')*p
l=tau*h-10*p
assert h+l+F('1.38')*p==1
assert F('1.59')<h/m<F('1.61') and F('.399')<l/m<F('.4001')
assert 2*m+F('1.5')*p==1 and m>p/2
assert m*(1-p/(2*m))+p/2==m

# log 2 from 2 atanh(1/3), bounding the tail geometrically.
s=sum(F(2,(2*j+1)*3**(2*j+1)) for j in range(5))
assert F('.69')<s and s+F(2,11*3**11)/(1-F(1,9))<F('.70')
assert sum(F(20**j,factorial(j)) for j in range(26))>2/p
assert 160*F('.7')<=112 and 112+20<=132
# For |w| <= .01, |exp(w)-1-w| <= w^2 using the Taylor series.
def exp_err(w):
    assert 0<=w<=F('.01')
    return w+w*w
werr=F(2,10**6); gerr=F(4,10**15)
assert exp_err(112*p)<werr
wlo=1-werr; whi=1+werr
x0=F(1,2**160)
assert d+whi/((1-p)*x0)<2**161 and 161*F('.7')<113
assert d>F(1,2**7)
assert tau*exp_err(113*p*p)<gerr
glo=tau-gerr; ghi=tau+gerr
# B residual using W(x)/W(z)=exp(p log(x/z))
v=132*p
assert h*(gerr*(1+exp_err(v))+tau*v*v)/p+abs(h*tau-F('.2'))*132<F('.001')
print("PASS wages, returns, powers and uniform log estimate")

# Eventual bounds, all entries reset on the stated box.
assert 2*d+whi/(1-p)<2
assert (glo*h-l)/p>F('9.99')
assert (d+ghi)*30+1/(1-p)<F('9.99')
assert d+whi/((1-p)*25)<F('.06')
assert d+whi/((1-p)*20)<F('.061')
assert 2*whi<F('2.001') and F('.16')*wlo>F('.159')
assert F('.599')<F('.6')*wlo<F('.6')*whi<F('.601')
assert F('.4001')*whi<F('.401')
assert ghi<F('.251')
assert ghi*(F('.401')+F('.061')*3)<F('.159')
assert ghi*F('.601')<F('.159')
assert ghi*(F('2.001')+F('.061')*3)<F('.599')
assert h/m*wlo-40*p/m>F('1.5')
assert (d+glo)*40/whi+1/(1-p)>10+gerr*h/p
assert (d+ghi)*20/wlo+1/(1-p)<10-F('.2')*F('.70')-F('.001')
assert (d+glo)*40/whi+1/(1-p)>10+F('.2')*F('.70')+F('.001')
assert p*40/m<1
print("PASS trapping and reset bounds, stationary and continuation signs")

# Uniform errors for c, U and S.
rerr=(werr+p)/(1-p)
cerr=werr+rerr+d*x0
uerr=F('.3')*werr+rerr+gerr*(2+cerr)+tau*cerr
serr=rerr/20*(F('.852')+uerr)+(d+F(1,20))*uerr+F('.08')*werr+(
        gerr*(ghi+tau)*(2+cerr)+tau**2*cerr)
tol=F(1,10**5)
assert max(cerr,uerr,serr)<tol and F('.852')+tol<1
assert wlo*(F('.8')-tol)/40**2>F('.0004')
assert F('.08')*p*whi/20+ghi**2*p**2*whi*(2+tol)/(20**2*d)<F(1,10**8)
def s0(x,z):
    return (d+F(1,z))*(F('.8')+F('.26')*x)+F('.08')-tau**2*(2-x)
assert s0(0,20)>tol
assert s0(F('.2'),40)<-tol
assert s0(F('.01'),23)<-tol
assert s0(F('.1'),28)<-tol
assert s0(F('.2'),34)>tol
print("PASS second-date equation and strict derivative",cerr,uerr,serr)

# Four signs for J and zero demand in H on date zero.
assert d+glo+wlo/(40*(1-p))>F('.284')
assert (d+ghi+whi/(20*(1-p)))/wlo<F('.311')
assert 20*2**32>2**36 and F('.284')*19/whi>10-F('.2')*36*F('.69')+F('.001')
assert 23*100<2**12 and F('.311')*23<10-F('.2')*12*F('.70')-F('.001')
assert 28*10<2**9 and F('.311')*28<10-F('.2')*9*F('.70')-F('.001')
assert 34*5>2**7 and F('.284')*33/whi>10-F('.2')*7*F('.69')+F('.001')
assert 10-F('.2')*128*F('.69')+F('.001')<0
print("PASS J signs + - - + and date-zero H reset")
