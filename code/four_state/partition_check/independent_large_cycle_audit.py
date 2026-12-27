"""Independent audit: construct full simultaneous budget system rather than eliminate birth consumption.
All assertions exact except printed decimal render and transcendental T definition (algebraic proof).
"""
if not __debug__:
    raise SystemExit("Run without -O; exact assertions required.")

from fractions import Fraction as Q
from decimal import Decimal,localcontext
def solve(A,b):
 n=len(b);A=[list(map(Q,row))+[Q(rhs)] for row,rhs in zip(A,b)]
 for j in range(n):
  i=next(i for i in range(j,n) if A[i][j]);A[i],A[j]=A[j],A[i]
  d=A[j][j];A[j]=[v/d for v in A[j]]
  for i in range(j+1,n):
   d=A[i][j]
   if d:A[i]=[a-d*b for a,b in zip(A[i],A[j])]
 x=[Q(0)]*n
 for i in reversed(range(n)):x[i]=A[i][-1]-sum(A[i][j]*x[j] for j in range(i+1,n))
 return x
z=Q(1001,1000);alpha=Q(1,138);beta=Q(4,25);q=Q(1,100);delta=Q(1)
R=(Q(1,20),Q(1,20)/z**411);W=(Q(1),z**3);g=(Q(1,5),Q(1,5)/z**137)
for t in range(2):assert g[t]**3==beta*R[t]
# state sequence H0,H1,H2,L. Birth type b = calendar parity entering H0.
p=(1-q)/(4-3*q);ell=1/(4-3*q)
assert 3*p+ell==1 and (1-q)*ell==p and q*ell+p==ell
# vector (e0,e1,e2,eL,C0,C1,a01,a02,a03,a11,a12,a13)
def idx(b,i):assert 1<=i<=3;return 6+3*b+i-1
rows=[];rhs=[]
def row():return [Q(0)]*12
def eq(a,v=0):rows.append(a);rhs.append(v)
F=[[Q(1)]*4 for _ in range(2)]
for b in range(2):
 for i in range(1,4):F[b][i]=F[b][i-1]*g[(b+i)%2]
 for i in range(4):
  t=(b+i)%2; a=row();a[i]=W[t];a[4+b]=-F[b][i]
  if i>0:a[idx(b,i)]=R[t]
  if i<3:a[idx(b,i+1)]-=1
  eq(a)
# K(t) = p * sum over ages i=1..3 of inherited assets at date t
k=z**414
a=row()
for i in range(1,4):
 a[idx((1-i)%2,i)]+=p;a[idx((-i)%2,i)]-=p*k
eq(a)
a=row()
a[:4]=[p,p,p,ell]
for i in range(1,4):a[idx((-i)%2,i)]-=137*R[0]*p
eq(a)
a=row();a[4]=1;eq(a,1)
a=row();a[idx(0,1)]=1;eq(a,Q(1,5))
x=solve(rows,rhs);e=x[:4];C0=x[4:6];a=[[0]+x[6+3*b:9+3*b]+[0] for b in range(2)]
c=[[C0[b]*F[b][i] for i in range(4)] for b in range(2)]
K=[p*sum(a[(t-i)%2][i] for i in range(1,4)) for t in range(2)]
L=p*sum(e[:3])+ell*e[3]
assert min(e)>0 and min(C0)>0 and min(x[6:])>0
assert K[0]>0 and K[1]==k*K[0] and K[1]>K[0]
assert W[1]/W[0]==z**3 and R[1]/R[0]==z**(-411)
for t in range(2):assert R[t]*K[t]/(W[t]*L)==alpha/(1-alpha)
# direct support states (a,e-state), transition mass from current phase to next.
for t in range(2):
 tn=1-t
 mass={};nextmass={}
 def add(m,key,v):m[key]=m.get(key,Q(0))+v
 for i in range(4):
  b=(t-i)%2
  add(mass,(a[b][i],i),p)
  ap=a[b][i+1];cons=c[b][i]
  assert cons>0 and cons+ap==R[t]*a[b][i]+W[t]*e[i]
  if i<3:
   assert ap>0
   cn=c[b][i+1]
   assert cn**3==beta*R[tn]*cons**3
   add(nextmass,(ap,i+1),p)
  else:
   assert ap==0
   ratio=beta*R[tn]*((1-q)*(cons/c[tn][0])**3+q*(cons/(W[tn]*e[3]))**3)
   assert ratio<1
   print('rich reset ratio phase',t,float(ratio))
   add(nextmass,(0,0),p*(1-q));add(nextmass,(0,3),p*q)
 # extra zero-wealth L self-loop mass
 add(mass,(0,3),ell-p)
 cons=W[t]*e[3];assert cons>0
 ratio=beta*R[tn]*((1-q)*(cons/c[tn][0])**3+q*(cons/(W[tn]*e[3]))**3)
 assert ratio<1
 print('zero reset ratio phase',t,float(ratio))
 add(nextmass,(0,0),(ell-p)*(1-q));add(nextmass,(0,3),(ell-p)*q)
 target={}
 for i in range(4):
  b=(tn-i)%2;add(target,(a[b][i],i),p)
 add(target,(0,3),ell-p)
 assert nextmass==target and sum(mass.values())==1
 assert sum(asset*weight for (asset,i),weight in mass.items())==K[t]
 # resource market via aggregate household budgets and Euler factor shares
 C=p*sum(c[(t-i)%2][i] for i in range(4))+(ell-p)*cons
 assert C+K[tn]==R[t]*K[t]+W[t]*L
 assert sum(weight for (asset,i),weight in mass.items() if i==3)==ell
 # exact material amplitude lower bound (more than 7.95e-6)
assert K[1]/K[0]-1>Q(1,2)
print('PASS independent exact full linear system, Euler, reset, mass, market-clearing, Cobb share')
print('e',list(map(float,e)),'K',list(map(float,K)),'L',float(L))
print('assets',[[float(v) for v in aa] for aa in a],'consumption',[[float(v) for v in cc] for cc in c])
print('amplitude ratio',float(K[1]/K[0]-1))
# Independent analytic Jacobian: differentiate the eight cohort budget equations
# at fixed labor primitives e, P and production T. δ=1 => R'= (α−1)R/K, W'=αW/K.
J=[[Q(0)]*2 for _ in range(2)]
B=[r[4:] for r in rows[:8]]
for j in range(2):
 dr=[Q(0)]*2;dw=[Q(0)]*2
 dr[j]=(alpha-1)*R[j]/K[j];dw[j]=alpha*W[j]/K[j]
 dF=[[Q(0)]*4 for _ in range(2)]
 db=[]
 for birth in range(2):
  for i in range(1,4):
   t=(birth+i)%2
   dF[birth][i]=dF[birth][i-1]*g[t]+F[birth][i]*dr[t]/(3*R[t])
  for i in range(4):
   t=(birth+i)%2
   db.append(-dw[t]*e[i]-dr[t]*a[birth][i]+dF[birth][i]*C0[birth])
 dy=solve(B,db)
 for t in range(2):J[t][j]=p*sum(dy[idx((t-i)%2,i)-4] for i in range(1,4))-(t==j)
det=J[0][0]*J[1][1]-J[0][1]*J[1][0]
assert det!=0
print('Jacobian',[[float(v) for v in row] for row in J],'determinant',float(det))
