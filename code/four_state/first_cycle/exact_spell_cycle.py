'''Generate exact p=2 rational finite-support deterministic-spell equilibrium candidates.
Distinct active states 0,1,2 progress deterministically to reset 3. Reset self-loops q,
otherwise enters active 0. All active choices interior, reset choices zero. Uses exact
rational linear clearance in labor productivities, with rational price and Euler factors.
'''
from fractions import Fraction as F
from itertools import product
import json,sys
from verify_finite_cycle import verify,check
sys.set_int_max_str_digits(0)
q=F(1,100);pi0=F(1,1+3*(1-q));p=(1-q)*pi0;pi=[p,p,p,pi0];R0=F(1,20);beta=F(4,25);gamma=3;delta=F(1)
P=[[0,1,0,0],[0,0,1,0],[0,0,0,1],[1-q,0,0,q]]

def dot(a,b):return sum(x*y for x,y in zip(a,b))

def cohort(e,t,R,w,g):
 # start phase t, four dates including terminal reset; initial and terminal assets zero.
 D=F(1);Q=F(1);PV=F(0);den=F(0);growth=[]
 for i in range(4):
  tt=(t+i)%2
  if i:D/=R[tt];Q*=g[tt]
  PV+=D*w[tt]*e[i];den+=D*Q;growth.append(Q)
 C=PV/den;a=F(0);assets=[];s=[];c=[]
 for i in range(4):
  tt=(t+i)%2;assets.append(a);cc=C*growth[i];c.append(cc);a=R[tt]*a+w[tt]*e[i]-cc;s.append(a)
 check(a==0,'terminal asset not zero');return assets,s,c

def response(e,R,w,g):
 cohorts=[cohort(e,t,R,w,g) for t in [0,1]]
 agg=[sum(p*cohorts[(t-i)%2][1][i] for i in range(3)) for t in [0,1]]
 # savings at phase t equal K_{t+1}
 return agg,cohorts

def solve3(A,b):
 v=[list(row)+[rhs] for row,rhs in zip(A,b)];n=len(b)
 for j in range(n):
  k=next((k for k in range(j,n) if v[k][j]),None)
  if k is None:return None
  v[j],v[k]=v[k],v[j];pj=v[j][j];v[j]=[a/pj for a in v[j]]
  for k in range(n):
   if k!=j:
    h=v[k][j];v[k]=[a-h*b for a,b in zip(v[k],v[j])]
 return [row[-1] for row in v]

def build(alpha,N,fix,e0):
 # t=(1+1/N)^3, K1=t^den. Euler growth ratios are exact rational.
 h=1+F(1,N);t=h**3;K=[F(1),t**alpha.denominator];R=[R0,R0*t**(alpha.numerator-alpha.denominator)];A=R0/alpha;w=[A*(1-alpha),A*(1-alpha)*t**alpha.numerator];g=[F(1,5),F(1,5)*h**(alpha.numerator-alpha.denominator)]
 check(all(g[i]**gamma==beta*R[i] for i in range(2)),'Euler growth factor not exact')
 eq=[]
 for j in range(4):
  ej=[F(int(i==j)) for i in range(4)];ag,_=response(ej,R,w,g);eq.append(ag+[pi[j]])
 indices=[i for i in range(4) if i!=fix];b=[K[1],K[0],F(1)];b=[b[i]-eq[fix][i]*e0 for i in range(3)];sol=solve3([[eq[j][i] for j in indices] for i in range(3)],b)
 if sol is None:return None
 e=[None]*4;e[fix]=e0
 for j,v in zip(indices,sol):e[j]=v
 if min(e)<=0:return {'failure':'nonpositive e','e':list(map(float,e))}
 agg,coh=response(e,R,w,g);check(agg==K[::-1] and dot(pi,e)==1,'clearance arithmetic')
 # active state assets and choices from unique phase of entry. Reset rich from terminal age i=3, poor from self-loop.
 phase=[]
 for tt in range(2):
  atoms=[]
  for i in range(3):
   a,s,c=coh[(tt-i)%2];
   if s[i]<=0 or c[i]<=0:return {'failure':'nonpositive active choice or consumption','e':list(map(float,e)),'s':[[float(v) for v in z[1][:3]] for z in coh], 'c':[[float(v) for v in z[2]] for z in coh]}
   atoms.append([i,a[i],p,s[i]])
  rich_a=coh[(tt-3)%2][0][3];
  if rich_a<=0:return None
  atoms.extend([[3,rich_a,p,F(0)],[3,F(0),pi0-p,F(0)]])
  phase.append({'z':(F(1) if tt==0 else t),'atoms':atoms})
 d={'beta':str(beta),'alpha':str(alpha),'delta':str(delta),'A':str(A),'gamma':gamma,'e':list(map(str,e)),'P':[[str(x) for x in row] for row in P],'phase':[{'z':str(item['z']),'atoms':[[s,str(a),str(m),str(b)] for s,a,m,b in item['atoms']]} for item in phase]}
 try:proof=verify(d)
 except ValueError as exc:
  return {'failure':str(exc),'emin':float(min(e)),'smin':min(float(v) for _,s,_ in coh for v in s[:3])}
 return {'certificate':d,'proof':proof,'summary':{'alpha':str(alpha),'N':N,'fix':fix,'fixed_e':str(e0),'K':list(map(float,K)),'e':list(map(float,e)),'active_s':[[float(v) for v in s[:3]] for _,s,_ in coh],'consumption':[[float(v) for v in c] for _,_,c in coh]}}

def build_normalized(alpha,N,save_ratio):
 h=1+F(1,N);t=h**3;K=[F(1),t**alpha.denominator];R=[R0,R0*t**(alpha.numerator-alpha.denominator)];A=R0/alpha;w=[A*(1-alpha),A*(1-alpha)*t**alpha.numerator];g=[F(1,5),F(1,5)*h**(alpha.numerator-alpha.denominator)]
 check(all(g[i]**gamma==beta*R[i] for i in range(2)),'Euler growth factor not exact')
 eq=[]
 for j in range(4):
  ej=[F(int(i==j)) for i in range(4)];ag,coh=response(ej,R,w,g);eq.append(ag+[pi[j],coh[0][1][0]-save_ratio*coh[0][2][0]])
 e=solve3(list(map(list,zip(*eq))),[K[1],K[0],F(1),F(0)])
 check(e is not None and min(e)>0,'invalid e')
 agg,coh=response(e,R,w,g);check(agg==K[::-1] and dot(pi,e)==1,'clearance arithmetic')
 phase=[]
 for tt in range(2):
  atoms=[]
  for i in range(3):
   a,s,c=coh[(tt-i)%2];check(s[i]>0 and c[i]>0,'nonpositive active choice or consumption');atoms.append([i,a[i],p,s[i]])
  rich_a=coh[(tt-3)%2][0][3];check(rich_a>0,'nonpositive reset inherited wealth')
  atoms.extend([[3,rich_a,p,F(0)],[3,F(0),pi0-p,F(0)]])
  phase.append({'z':(F(1) if tt==0 else t),'atoms':atoms})
 d={'beta':str(beta),'alpha':str(alpha),'delta':str(delta),'A':str(A),'gamma':gamma,'e':list(map(str,e)),'P':[[str(x) for x in row] for row in P],'phase':[{'z':str(item['z']),'atoms':[[s,str(a),str(m),str(b)] for s,a,m,b in item['atoms']]} for item in phase]}
 proof=verify(d)
 return {'certificate':d,'proof':proof,'summary':{'alpha':str(alpha),'N':N,'save_ratio':str(save_ratio),'K':list(map(float,K)),'amplitude':float(K[1]-K[0]),'e':list(map(float,e)),'active_s':[[float(v) for v in s[:3]] for _,s,_ in coh],'consumption':[[float(v) for v in c] for _,_,c in coh]}}

def main(out):
 f=F(6341317252567625,10**16);c=[F(1,5)**i for i in range(4)];x=[F(1,10000),F(1,10000),F(4,25)*f,F(0)];e=[c[i]+x[i]-R0*(x[i-1] if i else 0) for i in range(4)];L=dot(pi,e);es=[u/L for u in e]
 for alpha,N,fix in product([F(1,266),F(2,531),F(1,265),F(3,797),F(4,1062)], [10**6,10**7,10**8],range(4)):
  e0=F(round(float(es[fix])*10**7),10**7)
  print('TRY',str(alpha),N,fix,flush=True)
  r=build(alpha,N,fix,e0)
  if r and 'certificate' in r:
   with open(out,'w') as fd:json.dump(r['certificate'],fd,indent=2)
   print('CERTIFIED',json.dumps(r['summary']),flush=True);return
  if r:print('FAIL',json.dumps(r),flush=True)
 print('NO SUCCESS')
if __name__=='__main__':main(sys.argv[1])
