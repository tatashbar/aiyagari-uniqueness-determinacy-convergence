'''Stationary uniqueness audit for the large exact cycle, original sparse topology.
Global interest screen + exact reset KKT uniform bound + polynomial enumeration of all deterministic borrowing masks.
Uses exact rational arithmetic and Sturm root isolations. No arbitrary asset grid.
'''
import sys,json
from fractions import Fraction as F
from itertools import product
import sympy as S
from verify_finite_cycle import check,rat,verify
sys.set_int_max_str_digits(0)

def run(d):
 verify(d);alpha=rat(d['alpha']);beta=rat(d['beta']);gamma=d['gamma'];e=list(map(rat,d['e']));P=[list(map(rat,row)) for row in d['P']];q=P[3][3];p=(1-q)/(1+3*(1-q));target=alpha/(1-alpha)
 check(alpha==F(1,138) and gamma==3 and rat(d['delta'])==1 and beta==F(4,25) and P==[[0,1,0,0],[0,0,1,0],[0,0,0,1],[1-q,0,0,q]],'specific witness only')
 # At high R≥Rbar, monotone lower bound using g_lower^3 ≤ beta Rbar; each term monotone in R and g(R).
 Rbar=F(3,50);glo=F(53,250) # .212 < cube root .0096≈.21253
 check(glo**3<beta*Rbar,'bad lower g bound');lower=p*Rbar*sum(max(0,glo*e[i]-e[i+1])/(Rbar+glo) for i in range(3));check(lower>target,'high-R screen failed')
 # For R<alpha, R E a≤R/(1−R)<alpha/(1−alpha). Any stationary equilibrium therefore alpha≤R<Rbar.
 # Construct finite-reset solution to every stationary R in screen by solving deterministic constrained episode.
 # Terminal rich reset consumption bounded above using only budget and zero wealth at episode entry.
 ghi=F(213,1000);check(ghi**3>beta*Rbar,'bad upper g bound')
 U=e[3]+Rbar*(e[2]+Rbar*e[1]+Rbar**2*e[0]);H=min(e[i]/ghi**i for i in range(4));reset_bound=beta*Rbar*((1-q)*(U/H)**3+q*(U/e[3])**3);check(reset_bound<1,'uniform reset KKT failed')
 print('GLOBAL SCREEN and RESET PASS',float(lower),float(target),float(reset_bound),flush=True)
 # finite deterministic episodes split at constraints; each segment consumes all by last date.
 g=S.symbols('g');sr=lambda x:S.Rational(x.numerator,x.denominator);R=g**3/sr(beta);es=list(map(sr,e));lo=S.Rational(1,10);hi=sr(ghi);check(F(1,10)**3<beta*alpha,'bad lower bracket')
 found=[]
 for mask in product([0,1],repeat=3):
  C=[None]*4;assets=[S.Integer(0)]*4;B=[None]*4;start=0
  for end in [i for i,v in enumerate(mask+(0,)) if v==0]:
   length=end-start+1
   c0=S.cancel(sum(es[start+j]*R**(length-1-j) for j in range(length))/sum(g**j*R**(length-1-j) for j in range(length)))
   a=S.Integer(0)
   for i in range(start,end+1):
    C[i]=S.cancel(c0*g**(i-start));assets[i]=a;a=S.cancel(R*a+es[i]-C[i]);B[i]=a
   check(a==0,'terminal segment budget mismatch');start=end+1
  clear=S.cancel(sr(p)*R*sum(B[:3])-sr(target));num,den=S.fraction(clear);poly=S.Poly(num,g).clear_denoms()[1];
  if poly.is_zero:raise RuntimeError('identically zero candidate')
  roots=poly.intervals(eps=S.Rational(1,10**9),inf=lo,sup=hi)
  print('MASK',mask,'degree',poly.degree(),'roots',[(float(a),float(b),m) for (a,b),m in roots],flush=True)
  # classify each root using exact interval sign via polynomial sign variation on isolating interval.
  # If inequality numerator vanishes identically or shares exact root, permit equality; strict active requires >0.
  inequalities=[(C[i],True) for i in range(4)]+[(B[i],True) for i in range(3) if mask[i]]+[(C[i+1]-g*C[i],False) for i in range(3) if not mask[i]]
  for (a,b),mult in roots:
   # Root may be algebraic or rational. Restrict to economic rate screen, exclude if outside; known bracket endpoints .1,.213.
   inequalities2=inequalities+[(R-sr(alpha),False),(sr(Rbar)-R,True)]
   status=[]
   for expr,strict in inequalities2:
    num1,den1=S.fraction(S.cancel(expr));Q=S.Poly(num1*den1,g).clear_denoms()[1]
    if Q.is_zero: status.append(not strict);continue
    if a==b:
     val=Q.eval(a);status.append(val>0 if strict else val>=0);continue
    from verify_polynomial_box import I
    interval=I(F(int(a.p),int(a.q)),F(int(b.p),int(b.q)));result=I(0)
    for coef in Q.all_coeffs():result=result*interval+I(F(int(coef.p),int(coef.q)))
    if result.lo>0:status.append(True)
    elif result.hi<0:status.append(False)
    else:raise RuntimeError('interval sign unresolved: refine root box')
   print('  root',float(a),float(b),'admissibility',status,flush=True)
   if all(status):found.append((mask,(a,b),mult))
 print('ADMISSIBLE ROOTS',[(m,float(a),float(b),k) for m,(a,b),k in found],flush=True)
 check(len(found)==1,'unique admissible root not established (duplicated masks possible at binding switches)')
 return {'stationary_unique':True,'g_interval':[str(v) for v in found[0][1]],'mask':list(found[0][0]),'global_lower_R':str(alpha),'global_upper_R':str(Rbar),'high_R_lower_bound_approx':float(lower),'reset_bound_approx':float(reset_bound)}
if __name__=='__main__':print(json.dumps(run(json.load(open(sys.argv[1]))),indent=2))
