"""Exact second cycle and its phase-dependent stable dimensions.
Uses the arithmetic and partition routine of unique.py. No floating point.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations
import unique as U
from unique import I,J,S,Z,O,q,band,LN2,smalllog,ex
if not __debug__: raise RuntimeError("assertions required")
r=F(1,5);d=F(1,10);Yz=F('.75');u=v=F('.001');w=F('.022');tot=u+v+w
earn=[1+u,r+v-r*u,r**2+w-r*v,r**3-r*w]
a=(r-d)*tot/((r-d)*tot+sum(earn)+Yz/2)
b=F('.0924')
assert a==F(4,2741) and earn==list(map(F,['1.001','.2008','.0618','.0036']))
def nonzero(i):return i.l>0 or i.u<0
def mag(x):return F(max(abs(x.l),abs(x.u)),S)
def pos(x):return x.l>0
def checkstat():
    @lru_cache(None)
    def growth(R):
        # R is an integer, r here the stationary return
        y=F(R,S)/r;k=0
        while y<1:y*=2;k-=1
        while y>=2:y/=2;k+=1
        return q(r)*ex(q(b)*(smalllog(q(y))+q(k)*LN2))
    U.Y=list(map(q,earn));U.D=q(d);U.target=q((r-d)*tot)
    U.growth_at=growth;U.B=q(b);U.R0=q(r)
    lo,hi=F('.1'),F('.5');Ghi=F('.22')
    assert growth(q(hi).l).u < q(Ghi).l
    assert growth(q(hi).l).l > q(F('.215')).u
    assert (hi-d)*(F('.215')*earn[0]-earn[1])/(hi+F('.215'))>(r-d)*tot
    assert min(earn[j]/Ghi**j for j in range(4))>F('.33')
    assert sum(earn[j]*hi**(3-j) for j in range(4))<F('.25')
    assert Ghi*max(Yz,F('.25'))<min(Yz,F('.33'))
    U.verify(100,199,False);U.verify(199,201,True);U.verify(201,500,False)
if __name__=='__main__':checkstat()
# All powers near 1, through degree 18 with tail at most .04^19/.96.
def power(x,c):
    y=x.v-O
    assert abs(c)<=1 and mag(y)<=F('.04')
    assert F('.04')**19/F('.96')<F(1,S)
    term=z=O
    for j in range(1,19):
        term=term*y*q((c+1-j)/j)
        z=z+term
    z=z+I(-1,1)
    return J(z,q(c)*z*x.d/x.v)
def Q(x):return J(q(x))
def prices(X):
    W=[power(x,a) for x in X]
    R=[Q(d)+Q(r-d)*power(x,a-1) for x in X]
    G=[Q(r)*power(Ri/Q(r),b) for Ri in R]
    return R,W,G
def plan(x,t,i,hold):
    R,W,G=prices(x)
    P=[Q(1)];H=[Q(1)]
    for k in range(1,4-i):
        j=(t+k)%len(x)
        P.append(P[-1]*R[j]);H.append(H[-1]*G[j])
    c=(R[t]*hold+sum((Q(earn[i+k])*W[(t+k)%len(x)]/P[k] for k in range(4-i)),Q(0)))/sum((H[k]/P[k] for k in range(4-i)),Q(0))
    A=hold
    savings=[]
    for k in range(3-i):
        j=(t+k)%len(x)
        A=R[j]*A+W[j]*Q(earn[i+k])-c*H[k]
        savings.append(A)
    assert pos(c.v-q(F('.03')))
    assert all(pos(z.v) for z in savings)
    if i==0:
        assert c.v.l>q(F('.95')).u and (c*H[3]).v.u<q(F('.01')).l
        assert all(x.v.l>q(F('.99')).u and x.v.u<q(F('1.01')).l for x in W)
        assert all(z.v.u<q(F('.21')).l for z in G)
    return savings
center=[F('1.013559150965314403132'),F('.985522094281127622537')]
radius=F(1,10**12)
inv=[[F('39755.5563'),F('-41667.6230')],[F('-45453.7214'),F('47399.3421')]]
def calc(rad,col):
    X=[J(band(z-rad,z+rad),q(int(i==col))) for i,z in enumerate(center)]
    E=[Q(-tot)*z for z in X]
    AA=[]
    for t in range(2):
        h=plan(X,t,0,Q(0))
        AA.append(h)
        for j,v in enumerate(h): E[(1+t+j)%2]=E[(1+t+j)%2]+v
    return E,[x.v for x in X],[[x.v for x in row] for row in AA]
def cycle():
    assert inv[0][0]*inv[1][1]!=inv[1][0]*inv[0][1]
    e=calc(0,0)[0]
    cols=[calc(radius,i)[0] for i in range(2)]
    for i in range(2):
        shift=mag(sum((q(inv[i][k])*e[k].v for k in range(2)),Z))
        lip=sum(mag(q(int(i==j))-sum((q(inv[i][k])*cols[j][k].d for k in range(2)),Z)) for j in range(2))
        print('row',i,'shift bound',shift,'row sum bound',lip)
        assert shift<radius/100 and lip<F(1,100)
    assert (center[0]-radius)/(center[1]+radius)>F('1.028')
    return calc(radius,0)[1:]
def derivative(zz):
    def col(j):
        z=[J(v,q(int(i==j))) for i,v in enumerate(zz)]
        x=[z[0],z[3],z[4],z[5]]
        s=[plan(x,0,i,hold)[0] for i,hold in enumerate([Q(0),z[1],z[2]])]
        return [v.d for v in [z[3],s[0],s[1],z[4],sum(s,Q(0))-Q(tot)*z[3]]]
    A=list(zip(*(col(j) for j in range(6))))
    assert pos(A[4][5])
    last=[(Z-x)/A[4][5] for x in A[4][:5]]
    return [[v+w*row[5] for v,w in zip(row[:5],last)] for row in A[:4]]+[last]
def product(A,B):
    return [[sum((u*v for u,v in zip(row,col)),Z) for col in zip(*B)] for row in A]
def det(A):
    z=Z
    for p in permutations(range(len(A))):
        term=q((-1)**sum(i>j for k,i in enumerate(p) for j in p[k+1:]))
        for i,j in enumerate(p):term=term*A[i][j]
        z=z+term
    return z
def char(A,x):
    return [[(x if i==j else Z)-v for j,v in enumerate(row)] for i,row in enumerate(A)]
def signs(A,ranges):
    roots=[]
    for l,h in ranges:
        x,y=map(F,[l,h]);assert x<y
        p0,p1=[det(char(A,q(z))) for z in (x,y)]
        assert (p0*p1).u<0,(x,y,p0,p1)
        print('opposite signs',l,h)
        roots.append(band(x,y))
    total=sum((A[i][i] for i in range(5)),Z)
    value=det(A)
    for z in roots:
        total=total-z;value=value/z if z.l>0 else (Z-value)/(Z-z)
    print('remaining sum and product',total,value)
    assert (total*total-q(4)*value).u<0 and value.l>0 and value.u<S
    return roots
def row(A,x):
    B=char(A,x)
    return [q((-1)**(i+4))*det([r[:4] for j,r in enumerate(B) if j!=i]) for i in (3,4)]
if __name__=='__main__':
    (h,l),(H,L)=cycle()
    # Active spells beginning at zero in any numbered label. Terminal reset slack.
    for i,j in ((h,l),(l,h),(O,O)):
        x=[J(i),J(j),J(i),J(j)]
        R,W,G=prices(x)
        assert all(z.v.u<q(F('.21')).l for z in R)
        for k in range(3):plan(x,0,k,Q(0))
    assert (F('1.01')*earn[3]+2*F('.21'))*F('.21')<Yz*F('.99')
    assert (F('1.01')*Yz+2*F('.21'))*F('.21')<F('.95')
    T=derivative([O,q(u),q(v),O,O,O])
    roots=signs(T,[('-1.00006','-1.00004'),('.0298','.0299'),('1.0744','1.0745')])
    a1,b1=row(T,roots[0]);a2,b2=row(T,roots[2])
    minor=a1*b2-b1*a2
    print('unstable cofactor minor',minor)
    assert nonzero(minor)
    X=derivative([h,L[0],H[1],l,h,l]);Y=derivative([l,H[0],L[1],h,l,h])
    for M in [product(Y,X),product(X,Y)]:
        roots=signs(M,[('.000889','.000890'),('.99979','.99980'),('1.15479','1.15480')])
        a1,b1=row(M,roots[2])
        print('unstable cofactor',b1)
        assert nonzero(b1)
    print('PASS unique steady state, two-cycle and phase-dependent local dimensions')
