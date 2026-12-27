"""Exact algebra checks for Theorem thm:long. Python 3, stdlib only.

Run python longcheck.py [largest_m], default 24.
This checks rational identities in the proof. It does not certify any
particular positive perturbation size or test global determinacy.
"""
from fractions import Fraction as F
import sys


def check(m):
    n, q, C = m + 2, 2, 8
    D = sum(q**h for h in range(n))
    W = [sum(q**h for h in range(j, n)) for j in range(n)]
    t = F(1, 64*D)
    for B in [-t*W[m], -t*W[m]+t/2]:
        u = [F(0), F(1)] + [(B+t*W[j])/q**(j-1) for j in range(2,m+1)]
        u += [(D+B-1+t*W[1]+t*W[m+1])/q**m, F(0)]
        assert all(u[j]>0 for j in range(1,n) if j!=m)
        assert (u[m]==0)==(B==-t*W[m])
        y=[C+u[j+1]-u[j]/q for j in range(n)]
        assert min(y)>0
        # Differentiate terminal assets directly, holding c fixed.
        cols=[]
        for l in range(1,m+1):
            h=F(0)
            growth=F(0)
            for j in range(n):
                shock=int(j>0 and (j-l)%m==0)
                growth-=t*shock
                h=(h-u[j]*shock)/q-growth
            cols.append(-h*q**(n-1)/D-(l==1))
        assert cols == [B/D]*m
        # Independently differentiate the full prefix ratio at z=1.
        N1=-sum(j*y[j]*q**j for j in range(n))
        D1=(t/C-1)*sum(j*q**j for j in range(n))
        assert 1-(N1-C*D1)/D == -m*B/D >0
        # Absolute determinant of the IFT Jacobian at the centered pulse.
        mat=[[m*B/D]+[(F((i+j-1)%m==0)-F(1,m))*q**(j-1)/D
                     for j in range(2,m+1)] for i in range(m)]
        det=F(1)
        for j in range(m):
            k=next(i for i in range(j,m) if mat[i][j])
            mat[j],mat[k]=mat[k],mat[j]
            det*=abs(mat[j][j])
            for i in range(j+1,m):
                coef=mat[i][j]/mat[j][j]
                for l in range(j,m):
                    mat[i][l]-=coef*mat[j][l]
        assert det==abs(m*B)*q**(m*(m-1)//2)/D**m
    # H'(2) is the strictly positive remainder from the infinite series.
    assert 1-sum(F(j,q**(j+1)) for j in range(1,m))==F(m+1,2**m)>0
    # Telescoping bracket after multiplication by D_n, in ascending powers.
    lhs=[F(0)]+[F(1)]*(m+1)
    lhs[m]-=F(D-1,q**m)
    H=F(q+1)+sum(F(1,q**j) for j in range(1,m))
    assert lhs == [0]+[1]*(m-1)+[1-H,1]

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Do not disable assertions.")
    last=int(sys.argv[1]) if len(sys.argv)>1 else 24
    if last<3:
        raise ValueError("largest_m must be at least three")
    for m in range(3,last+1):
        check(m)
    print("PASS: exact algebra for prescribed periods 3 through",last)
