"""Four-state comparison. Python 3.11+ with assertions enabled, no dependencies.
The phase law and productivity data are the exact Paper I fixture. Rebuild it
by running the four-state replication script supplied with that paper.
"""
from fractions import Fraction as F
from itertools import permutations
import json, sys
from pathlib import Path
if not __debug__: raise RuntimeError("Enable assertions")
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
Q=10**38
class I:
    def __init__(self,l,h=None):
        if h is None:
            l=F(l)
            self.l,self.h=l*Q//1,-(-l*Q//1)
        else:
            self.l,self.h=l,h
        assert self.l<=self.h
    def __neg__(a): return I(-a.h,-a.l)
    def __add__(a,b):
        b=iv(b)
        return I(a.l+b.l,a.h+b.h)
    __radd__=__add__
    def __sub__(a,b): return a+-iv(b)
    def __rsub__(a,b): return iv(b)+-a
    def __mul__(a,b):
        b=iv(b)
        v=[x*y for x in (a.l,a.h) for y in (b.l,b.h)]
        return I(min(v)//Q,-(-max(v)//Q))
    __rmul__=__mul__
    def __truediv__(a,b):
        b=iv(b)
        assert b.l*b.h>0
        return a*I(Q**2//b.h,-(-Q**2//b.l))
    def __rtruediv__(a,b):return iv(b)/a
    def __repr__(a):return str((a.l/Q,a.h/Q))
    def sign(a):
        assert a.l*a.h>0,a
        return 1 if a.l>0 else -1
    def inside(a,l,h):assert F(l)*Q<a.l<=a.h<F(h)*Q,a

def iv(x):return x if isinstance(x,I) else I(x)
def band(l,h):return I(I(l).l,I(h).h)
def prod(xs):
    v=I(1)
    for x in xs:v=v*x
    return v
def det(M):
    n=len(M)
    return sum((-1)**sum(a>b for i,a in enumerate(s) for b in s[i+1:])*
               prod(M[i][j] for i,j in enumerate(s)) for s in permutations(range(n)))
def mul(A,B):return [[sum(x*y for x,y in zip(r,c)) for c in zip(*B)] for r in A]

fixture=json.loads(Path(__file__).parent.joinpath('first_cycle','exact_spell_large_independent.json').read_text())
alpha,beta,p=F(1,138),F(4,25),F(99,397)
assert [F(fixture[t]) for t in ('alpha','beta','delta','gamma','A')]==[alpha,beta,1,3,F(69,10)]
assert [list(map(F,l)) for l in fixture['P']]==[[0,1,0,0],[0,0,1,0],[0,0,0,1],[F(99,100),0,0,F(1,100)]]
e=list(map(F,fixture['e']))
assert p*sum(e[:3])+F(100,397)*e[3]==1
z=F(1001,1000)
k=z**414
assert k>F(3,2)
for x,y in zip([k,z**3,(F(69,10)*z**3-1)/(F(69,10)-k)],[512544,3003,98983]):
    assert abs((x-1)*10**6-y)<F(1,2)
print("Capital, output and consumption increases in percent",*[float(100*(x-1)) for x in [k,z**3,(F(69,10)*z**3-1)/(F(69,10)-k)]])

def station(g):
    R=g*g*g/beta
    c=sum(e[j]/prod(R for _ in range(j)) for j in range(4))/sum(prod(g/R for _ in range(j)) for j in range(4))
    a=[I(0)]
    for j in range(3):
        a.append(R*a[-1]+e[j]-c)
        c=c*g
    return p*R*sum(a)-F(1,137),a,R
l,h=F(12434,67243),F(9657,52225)
assert station(I(l))[0].sign()*station(I(h))[0].sign()==-1
g=band(l,h);_,a,R=station(g)
assert all(x.l>0 for x in a[1:])
print('Steady R',R,'assets',a[1:])

# Each block contains gross return, Euler growth, wage, K/p and inherited
# assets indexed by age. Units are stationary wage or the low-phase wage.
ss=[(R,g,I(1),1/(137*p*R),a)]
ph=[]
for t,rec in enumerate(fixture['phase']):
    assert F(rec['z'])==z**(3*t)
    a=[I(max(F(v) for j,v,m,b in rec['atoms'] if j==i)/F(137,20)) for i in range(4)]
    ph.append((I(z**(-411*t)/20),I(z**(-137*t)/5),I(z**(3*t)),I(k**t/(p*F(137,20))),a))

# Vary the log of each of four capitals. Use the differentiated final
# budget to determine the first consumption change, then propagate forward.
def spell(block,t,i,dx,da):
    b=block[t%len(block)]
    c=b[0]*b[4][i]+b[2]*e[i]-block[(t+1)%len(block)][4][i+1]
    D=I(1);G=I(1);dlog=I(0);num=I(0);den=I(0);flow=[]
    for j in range(4-i):
        R,g,w,S,a=block[(t+j)%len(block)]
        if j:
            D=D/R;G=G*g;dlog=dlog+F(alpha-1,3)*dx[j]
        dY=(R*(alpha-1)*a[i+j]+w*alpha*e[i+j])*dx[j]
        f=dY-c*G*dlog+(R*da if not j else 0)
        num=num+D*f;den=den+D*G;flow.append((R,f,G))
    out=[I(0)]
    for R,f,G in flow: out.append(R*out[-1]+f-G*(num/den))
    assert out[-1].l<=0<=out[-1].h
    return out
def J(block,t):
    col=[];q=block[(t+1)%len(block)][3]
    for j in range(6):
        x,u,v,y,h,w=[I(int(j==i)) for i in range(6)]
        d=[spell(block,t,i,[x,y,h,w],b)[1] for i,b in enumerate([0,u,v])]
        col.append([y,d[0],d[1],h,w,sum(d)-q*y])
    A=list(zip(*col));pivot=A[5][5]
    print('terminal derivative',pivot)
    pivot.inside(*([('1.029','1.030'),('1.244','1.246')][t] if len(block)>1 else ('1.141','1.142')))
    return [[row[j]-row[5]*A[5][j]/pivot for j in range(5)] for row in A[:5]]
def periodic(block):
    # Derivative of K minus saving with respect to log K in each phase.
    M=[]
    for j in range(2):
        B=[spell(block,t,0,[int((t+r)%2==j) for r in range(4)],0) for t in range(2)]
        M.append([p*(block[t%len(block)][3]*int(j==t)-sum(B[(t-i)%2][i] for i in range(1,4))) for t in range(2)])
    return det(M)
def poly(M):
    # Coefficients of det(xI-M), starting at degree zero.
    coeff=[I(0)]*6
    for s in permutations(range(5)):
        v=[I((-1)**sum(a>b for i,a in enumerate(s) for b in s[i+1:]))]
        for i,j in enumerate(s):
            v=[-M[i][j]*x+y*int(i==j) for x,y in zip(v+[I(0)],[I(0)]+v)]
        coeff=[x+y for x,y in zip(coeff,v)]
    return coeff
def evalp(c,x):
    v=I(0)
    for t in c[::-1]:v=v*x+t
    return v
def normal(M,x):
    B=[[x*int(i==j)-M[i][j] for j in range(5)] for i in range(5)]
    return [(-1)**(i+4)*det([row[:4] for j,row in enumerate(B) if j!=i]) for i in (3,4)]
def test(M,boxes,steady):
    c=poly(M);c[0].sign()
    # Rouche on radius 1/10 using the cubic coefficient.
    assert min(abs(c[3].l),abs(c[3].h))>sum(max(abs(t.l),abs(t.h))*F(10)**(3-i) for i,t in enumerate(c) if i!=3)
    c[3].sign()
    n=[]
    for l,h in boxes:
        signs=[evalp(c,I(y)).sign() for y in [l,h]]
        assert signs[0]!=signs[1]
        print("root bracket",l,h,"signs",signs)
        if steady or F(l)>1:n.append(normal(M,band(l,h)))
    a=det(n) if steady else n[0][1]
    print('projection minor',a);a.sign()
    if steady:a.inside('-14.15','-14.05')
    elif M is ML:a.inside('8.61','8.65')
    else:a.inside('15.35','15.41')

D0,D1=periodic(ss),periodic(ph)
print('two-price determinants in wage units',D0,D1)
assert D0.sign()==1 and D1.sign()==-1
test(J(ss,0),[('-1.003','-1.002'),('1.536','1.537')],True)
A,B=J(ph,0),J(ph,1)
ML,MH=mul(B,A),mul(A,B)
for M in (ML,MH):
    test(M,[('.992','.993'),('2.409','2.410')],False)
print('PASS four-state local dynamics and periodic indices')
# Uniform regime on the invariant wealth interval [0,1/2] at stationarity.
# At H_i saving at zero lies in [a_(i+1)-R*a_i,a_(i+1)].
_,a,R=station(g)
assert R.h<Q//25
for i in range(3):
    assert (a[i+1]-R*a[i]).l>0 and a[i+1].h<38*Q//100
b=e[3]+R/2
assert (e[0]-a[1]).l>2*Q
reset=beta*R*(F(99,100)*prod(b/2 for _ in range(3))+F(1,100)*prod(b/e[3] for _ in range(3)))
print('Reset upper test at 1/2',reset)
assert reset.h<Q//10
assert D0.l>47*Q//100000 and D0.h<48*Q//100000
assert D1.l> -89*Q//100000 and D1.h< -88*Q//100000
print('PASS invariant regime and two-price determinant bounds')
