'''Exact rational derivative of deterministic-spell capital response at a verified candidate.
For normalized exact_spell_independent.json topology. Independent revenue and consumption derivative
via product rule, not finite differences. Nonzero determinant + strict KKT gives local degree.
'''
import json,sys
from fractions import Fraction as F
from verify_finite_cycle import verify,rat,check
sys.set_int_max_str_digits(0)

def run(d):
 proof=verify(d);alpha=rat(d['alpha']);A=rat(d['A']);beta=rat(d['beta']);gamma=d['gamma'];e=list(map(rat,d['e']));check(gamma==3 and rat(d['delta'])==1 and len(e)==4 and len(d['phase'])==2,'specific topology required')
 P=[list(map(rat,row)) for row in d['P']];q=P[3][3];check(P==[[0,1,0,0],[0,0,1,0],[0,0,0,1],[1-q,0,0,q]],'specific reset topology required')
 mass=(1-q)/(1+3*(1-q));z=[rat(item['z']) for item in d['phase']];K=[v**alpha.denominator for v in z];R=[A*alpha*v**(alpha.numerator-alpha.denominator) for v in z];w=[A*(1-alpha)*v**alpha.numerator for v in z]
 # Compute exact Euler growth from candidate path consumption ratios.
 S=[{(s,rat(a)):(rat(m),rat(b)) for s,a,m,b in item['atoms']} for item in d['phase']]
 def unique_state(t,s):
  rows=[(a,b) for (ss,a),(m,b) in S[t].items() if ss==s];check(len(rows)==1,'need unique productive asset state');return rows[0]
 def state_c(t,s):
  a,b=unique_state(t,s);return R[t]*a+w[t]*e[s]-b
 growth=[state_c(t,1)/state_c(1-t,0) for t in range(2)];check(all(g**gamma==beta*r for g,r in zip(growth,R)),'growth factor mismatch')
 J=[[F(0)]*2 for _ in range(2)]
 for j in range(2):
  RR=[(alpha-1)*R[t]/K[t] if t==j else F(0) for t in range(2)];ww=[alpha*w[t]/K[t] if t==j else F(0) for t in range(2)];gg=[(alpha-1)*growth[t]/(gamma*K[t]) if t==j else F(0) for t in range(2)]
  values=[]
  for birth in range(2):
   PV=F(1);PVd=F(0);Q=F(1);Qd=F(0);num=den=numd=dend=F(0);factors=[]
   for i in range(4):
    t=(birth+i)%2
    if i:
     PV,PVd=PV/R[t],PVd/R[t]-PV*RR[t]/R[t]**2;Q,Qd=Q*growth[t],Qd*growth[t]+Q*gg[t]
    num+=PV*w[t]*e[i];numd+=(PVd*w[t]+PV*ww[t])*e[i];den+=PV*Q;dend+=PVd*Q+PV*Qd;factors.append((Q,Qd))
   C=num/den;Cd=(numd*den-num*dend)/den**2;B=Bd=F(0);der=[]
   for i,(qi,qdi) in enumerate(factors):
    t=(birth+i)%2;c=C*qi;cd=Cd*qi+C*qdi
    B,Bd=R[t]*B+w[t]*e[i]-c,RR[t]*B+R[t]*Bd+ww[t]*e[i]-cd;der.append(Bd)
   check(B==0 and Bd==0,'terminal budget derivative not zero');values.append(der)
  # E_t = aggregate asset demand at t − K_t. Demand formed by previous phase choices.
  for t in range(2):
   phase=1-t;J[t][j]=mass*sum(values[(phase-i)%2][i] for i in range(3))-int(t==j)
 det=J[0][0]*J[1][1]-J[0][1]*J[1][0];check(det!=0,'singular Jacobian')
 return {'det_sign':1 if det>0 else -1,'det_approx':float(det),'J_approx':[[float(v) for v in row] for row in J],'det_numerator_digits':len(str(abs(det.numerator))),'det_denominator_digits':len(str(det.denominator))}
if __name__=='__main__':print(json.dumps(run(json.load(open(sys.argv[1]))),indent=2))
