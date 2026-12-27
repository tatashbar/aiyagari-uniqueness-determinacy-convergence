import mpmath as m
from comppar import *
m.mp.dps=60
def Q(x):return m.mpf(x.numerator)/x.denominator
a,b=map(Q,[alpha,expo]);Y=list(map(Q,earn))
R0,D,S=map(Q,[r,d,tot])
def prices(x):
 R=[D+(R0-D)*k**(a-1) for k in x]; W=[k**a for k in x]
 G=[R0*(k/R0)**b for k in R];return R,W,G
def F(h,l,aux=False):
 x=h,l
 R,W,G=prices(x)
 E=[-S*k for k in x]
 AA=[]
 for t in range(2):
    J=[t,1-t,t,1-t]
    p=[m.mpf(1)];g=[m.mpf(1)]
    for j in J[1:]:
        p.append(p[-1]*R[j]);g.append(g[-1]*G[j])
    c=sum(Y[i]*W[j]/p[i] for i,j in enumerate(J))/sum(g[i]/p[i] for i in range(4))
    A=0
    for i,j in enumerate(J[:-1]):
        A=R[j]*A+W[j]*Y[i]-c*g[i]
        E[1-j]+=A;AA.append(A)
 return tuple(AA if aux else E)
def J(x0,u,v,x1,x2,x3):
 def f(x0,u,v,x1,x2,x3):
    R,W,G=prices([x0,x1,x2,x3])
    s=[]
    for i,q in enumerate([0,u,v]):
        p=[m.mpf(1)];g=[m.mpf(1)]
        for j in range(1,4-i):
            p.append(p[-1]*R[j]);g.append(g[-1]*G[j])
        c=(R[0]*q+sum(Y[i+j]*W[j]/p[j] for j in range(4-i)))/sum(g[j]/p[j] for j in range(4-i))
        s.append(R[0]*q+Y[i]*W[0]-c)
    return x1,s[0],s[1],x2,sum(s)-S*x1
 J=m.mp.jacobian(f,(x0,u,v,x1,x2,x3))
 T=J[:,:5]
 T[4,:]=-J[4,:5]/J[4,5]
 T[:4,:]+=J[:4,5:]*T[4,:]
 return T
if __name__=='__main__':
 print(alpha,earn)
 h,l=m.findroot(F,(1.01356,.9856))
 print(h,l)
 print(m.inverse(m.mp.jacobian(F,(h,l))))
 aa=F(h,l,True);print(aa)
 A=J(h,aa[3],aa[1],l,h,l)
 B=J(l,aa[0],aa[4],h,l,h)
 T=J(1,Q(u),Q(v),1,1,1)
 for M in [T,B*A,A*B]:
    print(m.nstr(M,8))
    print(m.nstr(m.eig(M)[0],18))
