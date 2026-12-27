"""Independent exact finite-partition market polynomial root count for large cycle fixture.
Conditional on global reset and interest bounds proved analytically.
No generic numerical root finder; Descartes transformation and rational brackets.
"""
if not __debug__:
    raise SystemExit("Run without -O; exact assertions required.")

import itertools,math
from fractions import Fraction as Q
from independent_large_cycle_audit import e,L,p,beta
z=Q(0); one=[Q(1)]
def add(a,b):
 c=[z]*max(len(a),len(b))
 for i,x in enumerate(a):c[i]+=x
 for i,x in enumerate(b):c[i]+=x
 return c
def mul(a,b):
 c=[z]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):c[i+j]+=x*y
 return c
def smul(a,v):return [x*v for x in a]
def powp(a,n):
 b=one
 for _ in range(n):b=mul(a,b)
 return b
def trim(a):
 while len(a)>1 and a[-1]==0:a=a[:-1]
 while len(a)>1 and a[0]==0:a=a[1:] # g>0, divide powers g
 return a
def ev(a,x):
 y=z
 for v in reversed(a):y=y*x+v
 return y
R=[z,z,z,1/beta]; g=[z,Q(1)]
def poly_for(mask):
 starts=[0]+[i+1 for i in range(3) if mask>>i&1];ends=[i-1 for i in starts[1:]]+[3]
 denom=[];Nsum=[]
 for s,t in zip(starts,ends):
  n=t-s+1
  D=[z];N=[z]
  for j in range(n):
   D=add(D,mul(powp(R,n-1-j),powp(g,j)))
   N=add(N,smul(powp(R,n-1-j),e[s+j]))
  S=[z]
  for j in range(1,n):
   B=[z];H=[z]
   for l in range(j):
    B=add(B,smul(powp(R,j-1-l),e[s+l]))
    H=add(H,mul(powp(R,j-1-l),powp(g,l)))
   S=add(S,add(mul(B,D),smul(mul(H,N),-1)))
  denom.append(D);Nsum.append(S)
 A=[z]
 for i,S in enumerate(Nsum):
  others=one
  for j,D in enumerate(denom):
   if j!=i:others=mul(others,D)
  A=add(A,mul(S,others))
 D=one
 for d in denom:D=mul(D,d)
 return trim(add(smul(mul(R,A),p),smul(D,-L/137))),starts,ends
def var(a,lo,hi):
 n=len(a)-1;c=[z]
 for i,x in enumerate(a):
  if x:c=add(c,smul(mul(powp([lo,hi],i),powp([Q(1),Q(1)],n-i)),x))
 signs=[(x>0)-(x<0) for x in c if x]
 return sum(a!=b for a,b in zip(signs,signs[1:]))
def bisect(a,l,h,n=18):
 assert ev(a,l)*ev(a,h)<0
 for _ in range(n):
  m=(l+h)/2
  if ev(a,m)==0:return m,m
  if ev(a,l)*ev(a,m)<0:h=m
  else:l=m
 return l,h
def policy(gv,starts,ends):
 rv=gv**3/beta
 C=[None]*4;A=[Q(0)]*5
 for s,t in zip(starts,ends):
  n=t-s+1
  D=sum(rv**(n-1-j)*gv**j for j in range(n))
  N=sum(rv**(n-1-j)*e[s+j] for j in range(n))
  for j in range(n):
   i=s+j;C[i]=(N/D)*gv**j
   A[i+1]=rv*A[i]+e[i]-C[i]
  assert A[t+1]==0
 return C,A
for mask in range(8):
 P,starts,ends=poly_for(mask)
 lo,hi=Q(1,10),Q(11,50)
 v=var(P,lo,hi);slo=(ev(P,lo)>0)-(ev(P,lo)<0);shi=(ev(P,hi)>0)-(ev(P,hi)<0)
 print('mask',mask,'degree',len(P)-1,'Descartes var',v,'endpoint signs',slo,shi,flush=True)
 if v==1 and slo*shi<0:
  l,h=bisect(P,lo,hi)
  c,a=policy((l+h)/2,starts,ends)
  print('  root bracket',float(l),float(h),'R',float(((l+h)/2)**3/beta),'a',list(map(float,a)),'corner slack cnext-g*c',[(i,float(c[i+1]-(l+h)/2*c[i])) for i in range(3) if mask>>i&1],flush=True)
# Rigorous interval certificate for both isolated roots.
def ia(x):return (x,x)
def plus(a,b):return(a[0]+b[0],a[1]+b[1])
def neg(a):return(-a[1],-a[0])
def times(a,b):
 x=[v*w for v in a for w in b];return(min(x),max(x))
def divide(a,b):assert b[0]>0;return times(a,(1/b[1],1/b[0]))
def power(a,n):
 r=ia(Q(1))
 for _ in range(n):r=times(r,a)
 return r
def ipolicy(gv,starts,ends):
 rv=divide(power(gv,3),ia(beta))
 C=[None]*4; A=[ia(Q(0))]*5
 for s,t in zip(starts,ends):
  n=t-s+1
  D=ia(Q(0));N=ia(Q(0))
  for j in range(n):
   D=plus(D,times(power(rv,n-1-j),power(gv,j)))
   N=plus(N,times(power(rv,n-1-j),ia(e[s+j])))
  for j in range(n):
   i=s+j;C[i]=times(divide(N,D),power(gv,j))
   A[i+1]=plus(plus(times(rv,A[i]),ia(e[i])),neg(C[i]))
  A[t+1]=ia(Q(0)) # exact endpoint identity by definition of block C
 return rv,C,A
for mask in [0,2]:
 P,starts,ends=poly_for(mask)
 l,h=bisect(P,Q(1,10),Q(11,50),30)
 r,C,A=ipolicy((l,h),starts,ends)
 assert r[0]>Q(1,138) and r[1]<Q(6,100)
 if mask==0:
  assert all(a[0]>0 for a in A[1:4]) and all(c[0]>0 for c in C)
  for cL in [C[3],ia(e[3])]:
   expr=times(times(ia(beta),r),plus(times(ia(Q(99,100)),power(divide(cL,C[0]),3)),times(ia(Q(1,100)),power(divide(cL,ia(e[3])),3))))
   assert expr[1]<1
   print('stationary reset ratio upper',float(expr[1]))
 else:
  slack=plus(C[2],neg(times((l,h),C[1])))
  assert slack[1]<0
  print('mask2 invalid exact upper slack',float(slack[1]))
 print('exact interval pass mask',mask,'g bracket',float(l),float(h))
# Independent conservative global stationary bound and reset inequalities.
# Algebraic derivations: see proof text. These rational bounds use only computed primitive e.
assert e[0]==Q(6,5) and Q(237,1000)<e[1]<Q(238,1000)
assert e[2]>Q(188,1000) and max(e)==Q(6,5)
assert Q(855,10**6)<e[3]<Q(856,10**6)
M=L/137; assert M<Q(2963,10**6)
Rcap=Q(6,100);glo=Q(212,1000)
assert glo**3<beta*Rcap
bound=p*Rcap*((glo*e[0]-Q(238,1000))/(Rcap+glo)+(glo*Q(188,1000)-Q(856,10**6))/(Rcap+glo))
assert bound>M
Rlo=Q(1,138)
assert Q(1,10)**3<beta*Rlo and beta*Rcap<Q(11,50)**3
# The global reset proof only needs even weaker R<.088.
r=Q(88,1000)
B=Q(6,5)/(1-r)
assert M/p<Q(119,10000) and r**5*B<Q(7,10**6)
assert M/p+r**5*B+e[3]<Q(128,10000)
assert e[3]/(1-r)<Q(128,10000)
cost=Q(1)/Q(6,5)**2+beta/Q(237,1000)**2+beta**2/Q(188,1000)**2+beta**3/((1-beta)*Q(855,10**6)**2)
assert cost<Q(1)/Q(12,1000)**2
assert (1-beta)*Q(855,10**6)**2>Q(76,100000)**2
rho=beta*r*(Q(99,100)*(Q(128,10000)/Q(12,1000))**3+Q(1,100)*(Q(128,10000)/Q(76,100000))**3)
assert rho<1
print("Exact global interest bound and conservative L-reset bound PASS",float(bound),float(rho))
