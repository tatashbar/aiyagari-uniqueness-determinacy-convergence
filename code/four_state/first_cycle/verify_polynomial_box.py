'''Rational box existence certificate for square polynomial systems.
No float math; sparse polynomial terms are [rational coefficient, list of nonnegative integer powers].
JSON schema: center, radii, C, equations, strict (optional), weak (optional).
The equations are accepted only if the box map is a strict contraction and a self-map.
Strict/weak inequalities are tested on the full box. Encoding economics into polynomials is separate.
'''
from fractions import Fraction as F
import json,sys

def check(c,m):
    if not c: raise ValueError(m)
def rat(x):
    check(type(x) in (int,str),'rational string or integer required');return F(x)
class I:
    def __init__(self,lo,hi=None):
        self.lo=F(lo); self.hi=F(lo if hi is None else hi);check(self.lo<=self.hi,'bad interval')
    def __add__(self,b):
        if not isinstance(b,I):b=I(b)
        return I(self.lo+b.lo,self.hi+b.hi)
    __radd__=__add__
    def __neg__(self):return I(-self.hi,-self.lo)
    def __sub__(self,b):return self+-b
    def __rsub__(self,b):return -self+b
    def __mul__(self,b):
        if not isinstance(b,I):b=I(b)
        a,c,d,e=self.lo*b.lo,self.lo*b.hi,self.hi*b.lo,self.hi*b.hi
        return I(min(a,c,d,e),max(a,c,d,e))
    __rmul__=__mul__
    def __pow__(self,k):
        check(type(k)==int and k>=0,'invalid exponent')
        if k==0:return I(1)
        a,b=self.lo**k,self.hi**k
        if k%2:return I(a,b)
        if self.lo<=0<=self.hi:return I(0,max(a,b))
        return I(min(a,b),max(a,b))
    def ab(self):return max(abs(self.lo),abs(self.hi))

def parse(poly,n):
    out=[]
    for c,exps in poly:
        check(len(exps)==n and all(type(k)==int and k>=0 for k in exps),'bad polynomial exponents')
        out.append((rat(c),exps))
    return out

def evalp(poly,x):
    s=I(0)
    for c,e in poly:
        t=I(c)
        for a,k in zip(x,e):t*=a**k
        s+=t
    return s

def diff(poly,j):
    return [(c*e[j],e[:j]+[e[j]-1]+e[j+1:]) for c,e in poly if e[j]]

def verify(d):
    x=list(map(rat,d['center'])); r=list(map(rat,d['radii'])); n=len(x)
    C=[list(map(rat,row)) for row in d['C']]
    check(n>0 and len(r)==n and min(r)>0 and len(C)==n and all(len(row)==n for row in C),'bad box shape')
    P=[parse(p,n) for p in d['equations']]; check(len(P)==n,'system must be square')
    # contraction certificate itself ensures invertibility of C: any left null vector would imply 1 is an eigenvalue of I-CDF.
    B=[I(a-b,a+b) for a,b in zip(x,r)]; X=[I(a) for a in x]
    fx=[evalp(p,X).lo for p in P]
    J=[[evalp(diff(p,j),B) for j in range(n)] for p in P]
    eta=[];rho=[]
    for i in range(n):
        d0=abs(sum(C[i][k]*fx[k] for k in range(n)))
        lip=sum((I(int(i==j))-sum(C[i][k]*J[k][j] for k in range(n))).ab()*r[j] for j in range(n))
        check(d0+lip<r[i],f'box inclusion failed at row {i}')
        eta.append((d0+lip)/r[i]);rho.append(lip/r[i])
    for p in d.get('strict',[]):check(evalp(parse(p,n),B).lo>0,'strict inequality uncertified')
    for p in d.get('weak',[]):check(evalp(parse(p,n),B).lo>=0,'weak inequality uncertified')
    return {'dimension':n,'max_box_ratio':str(max(eta)),'max_contraction_ratio':str(max(rho)),'strict_count':len(d.get('strict',[])),'weak_count':len(d.get('weak',[]))}

def selftest():
    d={'center':['29/20'],'radii':['1/20'],'C':[['1/3']], 'equations': [[[1,[2]],[-2,[0]]]],'strict':[[[1,[1]]]]}
    print(verify(d))
    d['strict']=[[[-1,[1]]]]
    try:verify(d)
    except ValueError:pass
    else:raise RuntimeError('false inequality accepted')
    print('PASS: algebraic square-root positive control and false-inequality rejection; no economic candidate claimed')
if __name__=='__main__':
    if len(sys.argv)==2 and sys.argv[1]=='--self-test':selftest()
    else:print(json.dumps(verify(json.load(open(sys.argv[1]))),indent=2))
