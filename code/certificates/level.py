"""Level coefficient of variation and autocorrelation. Exact rational endpoints."""
from fractions import Fraction as F
if not __debug__:
    raise RuntimeError('Run with assertions enabled.')
h=[103993,83776,51960,18817,-14172,-47501,-79496,-102368]
z=[F(k,100000) for k in h+[-x for x in h]]
N=len(z)
assert N==16 and sum(z)==0
steps=(-1,0,1)
X={(i,j): F(25,24)*z[i]-z[(i+j)%N] for i in range(N) for j in steps}
assert len(set(X.values()))==3*N
B=F(7,4)
assert max(abs(x) for x in X.values())*B<F('.62')
assert max(z)*B<2<F(675,146)
def moments(p):
    w={-1:F('.999')*(1-p),0:F('.001'),1:F('.999')*p}
    assert min(w.values())>0 and sum(w.values())==1
    mean=sum(x*w[j] for (i,j),x in X.items())/N
    assert mean==0
    V=sum(x*x*w[j] for (i,j),x in X.items())/N
    C=sum(x*w[j]*w[k]*X[(i+j)%N,k] for (i,j),x in X.items() for k in steps)/N
    assert F('.082')<V<F('.083') and V*B*B>F('.25')
    return V,C
v1,c1=moments(F(1,2))
v2,c2=moments(F('.999'))
assert v1==v2 and c1<F('-.03')*v1 and c2>F('.902')*v2
print('Common variance coefficient:',v1)
print('Endpoint correlations:',c1/v1,c2/v2)
print('PASS: all level CV in (0,.5] and lag-one level correlations in [0,.9].')
