"""Contraction certificate for the small cycle. Uses unique.py's interval arithmetic."""
from unique import I, J, q, S, Y, O, Z
from fractions import Fraction as F
if not __debug__: raise RuntimeError("run without -O")
def mag(x): return F(max(abs(x.l),abs(x.u)),S)
def power(x,b):
    # |binom(b,n)| <= 1 for |b|<=1. Tail after term 13 is <10^-24.
    z=x.v-O
    assert abs(b)<=1 and mag(z)<=F(1,100)
    c=v=O
    for i in range(1,14):
        c=c*z*q((b-i+1)/i)
        v=v+c
    v=v+I(-1,1)
    return J(v,x.d*q(b)*v/x.v)
a=F(1968,348743)
b=F(1163,10000)
s=F(41,1000)
assert a==F(6,25)*s/(F(8004+2003+819+45,8000)+F(3,8)+F(6,25)*s)
center=[F('1.003139902969355721953'),F('.996773381639908479725')]
radius=F(1,10**12)
B=[[F('-103716.332'),F('101732.041')],[F('109455.003'),F('-107499.073')]]
assert B[0][0]*B[1][1]!=B[0][1]*B[1][0]
def excess(rad,col):
    X=[J(I(q(x-rad).l,q(x+rad).u),q(int(i==col))) for i,x in enumerate(center)]
    W=[power(x,a) for x in X]
    R=[J(q(1,100))+J(q(6,25))*power(x,a-1) for x in X]
    G=[power(J(q(4))*r,b)/J(q(4)) for r in R]
    for w,r,g in zip(W,R,G):
        assert w.v.l>q(99,100).u and w.v.u<q(101,100).l and r.v.u<q(26,100).l
        assert g.v.l>0 and g.v.u<q(26,100).l
    E=[x*J(q(-s)) for x in X]
    for t in range(2):
        phases=[t,1-t,t,1-t]; P=[J(O)]; H=[J(O)]
        for j in phases[1:]:
            P.append(P[-1]*R[j]); H.append(H[-1]*G[j])
        c0=sum((J(Y[i])*W[j]/P[i] for i,j in enumerate(phases)),J(Z))/sum((H[i]/P[i] for i in range(4)),J(Z))
        assert c0.v.l>q(99,100).u and (c0*H[3]).v.u<q(2,100).l
        A=J(Z)
        for i,j in enumerate(phases[:-1]):
            A=A*R[j]+J(Y[i])*W[j]-c0*H[i]
            assert A.v.l>q(2,10000).u and A.v.u<q(41,1000).l
            E[1-j]=E[1-j]+A
    return E
E=excess(0,0); columns=[excess(radius,j) for j in range(2)]
for i in range(2):
    shift=mag(sum((q(B[i][k])*E[k].v for k in range(2)),Z))
    lip=sum(mag(q(int(i==j))-sum((q(B[i][k])*columns[j][k].d for k in range(2)),Z)) for j in range(2))
    print("row",i,"shift bound",shift,"row sum bound",lip)
    assert shift<radius/100 and lip<F(1,100)
assert (center[0]-radius)/(center[1]+radius)>F('1.00638')
assert (center[0]+radius)/(center[1]-radius)<F('1.00639')
print("PASS: strict self-map and contraction, feasible interior spells, ratio in (1.00638,1.00639)")
