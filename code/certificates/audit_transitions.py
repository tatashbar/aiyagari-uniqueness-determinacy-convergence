"""Independent rational interval check for stationary-labor indeterminacy.
The power enclosures operate directly on capital intervals. Polynomial
remainders are analytic. This code does not call another verifier.
"""
from fractions import Fraction as Q
if not __debug__:
    raise RuntimeError("Use Python with assertions enabled.")
scale = 10**48

def ceil_div(x, y):
    return -((-x)//y)

class I:
    def __init__(self, lo, hi=None):
        a=Q(lo)*scale
        b=Q(lo if hi is None else hi)*scale
        self.a=a.numerator//a.denominator
        self.b=ceil_div(b.numerator,b.denominator)
        assert self.a<=self.b
    @staticmethod
    def raw(a,b):
        assert a<=b
        x=I.__new__(I)
        x.a=a
        x.b=b
        return x
    def __neg__(self):
        return I.raw(-self.b,-self.a)
    def __add__(self,y):
        y=box(y)
        return I.raw(self.a+y.a,self.b+y.b)
    __radd__=__add__
    def __sub__(self,y):
        return self+(-box(y))
    def __rsub__(self,y):
        return box(y)+(-self)
    def __mul__(self,y):
        y=box(y)
        pts=[i*j for i in (self.a,self.b) for j in (y.a,y.b)]
        return I.raw(min(pts)//scale,ceil_div(max(pts),scale))
    __rmul__=__mul__
    def __truediv__(self,y):
        y=box(y)
        assert y.a>0
        return self*I.raw(scale**2//y.b,ceil_div(scale**2,y.a))
    def __rtruediv__(self,y):
        return box(y)/self
    def __lt__(self,y):
        return self.b<box(y).a
    def __gt__(self,y):
        return self.a>box(y).b
    def __repr__(self):
        return f'[{self.a},{self.b}]/10^48'

def box(y):
    return y if isinstance(y,I) else I(y)

def small_log(x):
    # x in [1,2], |v|<=1/3. Remainder <=2*(1/3)^121/(121*(1-1/9)).
    assert scale<=x.a<=x.b<=2*scale
    v=(x-1)/(x+1)
    a=I(0)
    for j in range(59,-1,-1):
        a=I(Q(1,2*j+1))+v*v*a
    assert Q(2,121*3**121)/(1-Q(1,9))<Q(1,scale)
    return 2*v*a+I.raw(-1,1)
ln2=small_log(I(2))
def logpoint(x):
    assert x>0
    r=Q(x,scale)
    k=0
    while r<1: r*=2; k-=1
    while r>2: r/=2; k+=1
    return k*ln2+small_log(I(r))
def power(x,b):
    # For |u|<10^-4, degree-11 exponential error <=2*10^-48/12! < 10^-48.
    u=I.raw(logpoint(x.a).a,logpoint(x.b).b)*b
    assert max(abs(u.a),abs(u.b))<scale//10000
    v=I(1)
    for k in range(11,0,-1):
        v=1+u*v/k
    return v+I.raw(-1,1)
p=I('0.00000001'); d=I('.01')
m=(1-3*p/2)/2
h=(1-I('1.38')*p+10*p)*4/5
l=1-I('1.38')*p-h
x0=I(Q(1,2**160))
# Avoid relative rounding at the microscopic starting point by keeping the
# product R(x0)*x0 intact, and using its analytic log for the wage.
w0=power(I(2),-160*p)
def price(x):
    w=power(x,p)
    r=d+w/((1-p)*x)
    g=power(r,p*p)/4
    return w,r,g

def spell(x,z):
    w1,r1,g1=price(x)
    w2,r2,g2=price(z)
    # Individual budgets. Only the A0 cohort holds assets at date 0.
    c0=2*(w0+d*x0+w0/(1-p)-x)
    c1=g1*c0
    a2=I('.6')*w1+r1*(2*x)-c1
    c2=r2*a2+I('.16')*w2
    hs=p*(z-a2/2)/m
    assert 0<c0 and 0<c1 and 0<a2<2 and 0<c2 and 0<hs<1
    assert l/m*w1>g1*h/m*w0
    assert h/m*w1-hs>I('1.5')
    # second residual is the D consumption less required growth from H.
    return c2-g2*c1, (l/m*w2+r2*hs-g2*(h/m*w1-hs))/p

def check():
    # Enclose the unique A1 root in z at each x endpoint, then check
    # the sign of the H Euler difference over that enclosure.
    bounds=[('0.00000025','21.61','21.63',1),
            ('0.00000030','21.61','21.63',-1),
            ('.156','31.30','31.32',-1),
            ('.160','31.65','31.67',1)]
    for a,b,c,sign in bounds:
        x=I(a)
        assert spell(x,I(b))[0]>0 and spell(x,I(c))[0]<0, a
        y=spell(x,I(b,c))[1]
        assert sign*y>0,(a,y)
        print('x',a,'z in',b,c,'H Euler sign',sign)
    # Check the full x intervals for existence of a continuous z root.
    for lo, hi in ((bounds[0][0],bounds[1][0]),(bounds[2][0],bounds[3][0])):
        # For a narrow first interval the direct product r1*x overestimates.
        # Use the exact substitution r1*x=d*x+w1/(1-p) instead.
        x=I(lo,hi)
        w1,r1,g1=price(x)
        c0=2*(w0+d*x0+w0/(1-p)-x)
        a2=I('.6')*w1+2*(d*x+w1/(1-p))-g1*c0
        assert 0<c0 and 1<a2<2 and l/m*w1>g1*h/m*w0
        for z,sign in [(I(20),1),(I(40),-1)]:
            w2,r2,g2=price(z)
            assert sign*(r2*a2+I('.16')*w2-g2*g1*c0)>0
        z=I(20,40)
        w2,r2,g2=price(z)
        dr=-w2/(z*z)
        assert dr*a2+I('.16')*w2*p/z-p*p*g2*dr/r2*g1*c0<0
        hs=p*(z-a2/2)/m
        assert 0<hs<1 and h/m*w1-hs>I('1.5')
    assert Q(bounds[2][0])/Q(bounds[1][0])==520000
    print("PASS: first capital ratio strictly greater than 520000")

if __name__=='__main__': check()

def spanned():
    # Sharper verification by an interval over every d in [0,1].
    # Choose constant B and B plus symmetric shifts, with the same mean.
    alpha=I('.9'); beta=I('.1'); d=I(0,1)
    human=[I('.100'),I('.101')]
    e=[10*x-y for x in human for y in human]
    L=sum(e)/4
    D=alpha/(1-alpha)*L/(10-d)
    mean=D+sum(human)/2
    assert mean-I('.25')>human[1]
    assert alpha*L/(1-alpha)*beta>I('.8')
    V=(1-alpha)*I('.91')/L
    M=I('.91')/I('.899')
    M=M*M
    r=3
    coeff=(V+r*M*V/(alpha-beta*r*M))/(alpha*alpha*(1-beta)*(r-1))
    assert coeff<I('.43') and beta*r*M<alpha and alpha*r>1
    print('PASS: stationary constant or symmetric two-point total wealth for all d')

if __name__=='__main__': spanned()

def partial_and_finite():
    # Independent evaluation of the all-depreciation log example.
    a,beta,p=Q('.10'),Q('.001'),Q('.99')
    ell=(1-a)*Q('.0001')/a
    q=(p-ell)/(1+beta*p)
    mult=1/((1-beta)*p)**2
    j=ell/p+(1-p)*mult*(1+ell)
    w=(1+beta)*j+beta*mult
    v=beta*(mult*(1+1/a)+j)
    b=a+(1-a)*beta
    s=(1-a)**2*beta
    r=6
    assert 0<q and r*v<1 and b<q
    D=2/(q*r)+1/(2*q*(r-1))+2*w/(q*(1-r*v))*(1+Q(r,r-1))
    G=2*b/q+2*s/(q*(1-b))+2*w/(q*(1-v))*(1+1/(1-b))
    assert D<Q('.497') and G<Q('.259')
    print("PASS partial depreciation D, G upper bounds",D,G)

    # Ten-label family. Use exact powers in fixed rational comparisons.
    a=Q(656,99581)
    d=Q('.01')
    m=Q(2,9)
    y=[Q(x,8000) for x in (8004,2003,819,45,2000)]
    L=m*(sum(y[:4])+y[4]/2)
    j=a*L/(1-a)/m
    assert j==Q('.00984')
    eps=Q(1,10**6)
    lower,upper=Q('.99'),Q('1.005')
    assert Q('.23')**656>lower**99581
    assert 2**656<upper**99581
    assert 2*d+L*upper/(m*(1-a))<2
    assert (Q('.347')/Q('.35'))**1000<d
    assert Q('.357')*Q('.23')/lower+j<Q('.347')*(y[0]-eps)-y[1]-eps
    assert d+j/Q('.23')<Q('.053')
    A=Q('1.1')
    R=Q('.053')
    assert upper*(max(y)+eps)+R*A<A
    assert lower*min((y[i]-eps)/Q('.35')**i for i in range(4))>Q('.129')
    assert Q('.35')*((y[4]+eps)*upper+R*A)<Q('.129')
    assert upper*(y[2]+eps)+R*A<Q('.162')
    assert upper*(y[3]+eps)<Q('.0057')
    c2=(Q('.0057')+R*Q('.162'))/Q('.347')
    assert c2<Q('.0412')<lower*(y[2]-eps)
    assert c2/Q('.347')<lower*(y[1]-eps)
    assert lower*(y[0]-eps)-c2/Q('.347')**2>Q('.6')
    left=Q('.6')
    assert d+j/left<Q('.027')
    assert j/left**2<Q('.03') and a/left<Q('.012')
    assert Q('.35')/1000/left<Q('.0006')
    assert Q('1.001')**1000>2
    B=list(map(Q,('.013','.037','.011','.004')))
    A=list(map(Q,('0','1.1','.31','.12')))
    for i in range(4):
        assert Q('.03')*A[i]+Q('.012')*(y[i]+eps)<B[i]
        if i<3: assert Q('.027')*A[i]+upper*(y[i]+eps)<A[i+1]
    C=[0,0,0,B[3]]
    for i in (2,1,0):
        C[i]=(Q('1.001')*(C[i+1]+Q('.027')*B[i])+Q('.0006')*Q('1.1'))/Q('.347')
    T=[0]
    for i in range(3):
        T.append(Q('.027')*T[i]+B[i]+C[i])
    assert sum(T)<Q('.264')
    print('PASS ten-state G aggregate sensitivity below .264')

if __name__=='__main__': partial_and_finite()
