"""Optional floating-point cross-check. Solve the 72-state invariant law directly.
The proof uses certificates/benchmark_match.py, independent of this locator.
"""
import numpy as np
from scipy.optimize import root
z=np.array([99819,94860,83437,66327,44698,20022,-6018,-31648,-55121,-74838,-89454,-97975])/1e5
z=np.r_[z,-z]
i,j=np.repeat(np.arange(24),3),np.tile([-1,0,1],24)
k=(i+j)%24
def calc(bp,show=False):
 b,p=bp
 w=np.array([.99*(1-p),.01,.99*p])
 T=(k[:,None]==i[None,:])*w[j+1][None,:]
 pi=np.linalg.lstsq(np.vstack([T.T-np.eye(72),np.ones(72)]),np.r_[np.zeros(72),1],rcond=None)[0]
 assert np.max(abs(pi@T-pi))<1.e-12 and min(pi)>0
 h=24+b*z[i]
 ell=(25/24)*h-T@h
 v=np.log(ell); v-=pi@v
 sigma=(pi@v**2)**.5
 rho=(pi*v)@(T@v)/sigma**2
 if show:print('independent numerical cross-check',bp,'levels',ell.min(),ell.max(),'mean',pi@ell,'log SD',sigma,'rho',rho)
 assert abs(pi@ell-1)<1e-12
 return np.array([sigma-np.log(1.5)/2,rho-.8])
c=np.array([1.044020,.956893]);p=root(calc,c)
assert p.success and np.all(abs(p.x-c)<[.00050,.0100]) and max(abs(calc(p.x,True)))<1e-11
