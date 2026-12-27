#!/usr/bin/env python3
"""Independently derive anti-phase and uniform derivatives from closed-form household PV budget.
No finite differences. Sympy exact rational arithmetic in stationary family parameter f.
"""
import sympy as s
f=s.symbols('f', positive=True); R=s.Rational(1,20); beta=s.Rational(4,25); g=s.Rational(1,5); gamma=3;q=s.Rational(1,100)
pi=(1-q)/(4-3*q);pL=1/(4-3*q)
x=[s.Rational(1,10000),s.Rational(1,10000),s.Rational(4,25)*f,0];c=[g**i for i in range(4)];e=[c[i]+x[i]-R*(x[i-1] if i else 0) for i in range(4)]
K=pi*sum(x);L=pi*sum(e[:3])+pL*e[3];alpha=s.factor(R*K/(L+R*K)); eta=1-alpha
assert beta*R==g**gamma
assert s.simplify(sum(e[i]*R**(-i) for i in range(4))-sum(c[i]*R**(-i) for i in range(4)))==0

def supply_direction(sign):
    # sign(i) determines relative derivative of current phase K for H0 start.
    # PV wage derivative alpha sign_i, return derivative -eta sign_i;
    # consumption growth derivative -eta/gamma times cumulative signs of next-dates.
    S=[sum(sign(j) for j in range(1,i+1)) for i in range(4)]
    Nprime=sum(R**(-i)*e[i]*(alpha*sign(i)+eta*S[i]) for i in range(4))
    Dprime=sum(R**(-i)*c[i]*eta*(1-s.Rational(1,gamma))*S[i] for i in range(4))
    c0p=s.factor((Nprime-Dprime)/sum(R**(-i)*c[i] for i in range(4)))
    ap=[]
    for i in range(4):
        prev=x[i-1] if i else 0; prevp=ap[-1] if i else 0
        ap.append(s.factor(R*prevp-R*eta*sign(i)*prev+alpha*sign(i)*e[i]-c[i]*(c0p-eta*S[i]/gamma)))
    assert s.simplify(ap[-1])==0
    # current high phase receives saving at prior low calendar date; for anti direction
    # a saver of age i living in previous low calendar date started in phase -sign(i).
    supply=s.factor(sum(-sign(i)*ap[i] for i in range(3))/sum(x)) if sign(1)==-1 else s.factor(sum(ap)/sum(x))
    return supply
A=supply_direction(lambda i:(-1)**i); U=supply_direction(lambda i:1)
print('alpha =',alpha); print('anti supply derivative =',s.factor(A));print('uniform supply derivative =',s.factor(U))
print('anti residual =',s.factor(A-1)); print('uniform residual =',s.factor(U-1))
lo,hi=s.Rational(3,5),s.Rational(7,10)
assert (A-1).subs(f,lo)<0 and (A-1).subs(f,hi)>0
print('Exact endpoint anti residuals:',(A-1).subs(f,lo),(A-1).subs(f,hi))
# independently inspect polynomial coefficients of U. Denominator positive for positive f.
num,den=s.fraction(s.factor(U)); print('U numerator:',s.Poly(num,f));print('U denominator:',s.factor(den));print('U numerator at hi:',num.subs(f,hi))
assert s.Poly(den,f).all_coeffs()[0]>0 and all(v>0 for v in s.Poly(den,f).all_coeffs())
assert num.subs(f,hi)<0 and all(v>=0 for v in s.Poly(s.diff(num,f),f).all_coeffs())
# terminal-reset maximal inherited c = c3. LHS normalized by c3^-gamma.
reset_bound=beta*R*((1-q)*c[-1]**gamma+q/(1-hi)**gamma)
assert reset_bound<1
print('uniform strict reset ratio bound:',reset_bound)
print('PASS: exact independent derivative signs and KKT margin; IVT/IFT proof uses continuity and uniform nonzero symmetric derivative.')
