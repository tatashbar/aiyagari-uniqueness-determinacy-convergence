import numpy as np
import scipy.optimize as so
r=.25;d=.01;g0=.25;Yz=.75
def setp(u=.0005,v=.0005,w=.04):
 global S,Y,a
 S=u+v+w
 Y=np.array([1+u,g0+v-r*u,g0**2+w-r*v,g0**3-r*w])
 a=(r-d)*S/((r-d)*S+Y.sum()+Yz/2)
setp()
def eq(alpha,b,assets=False):
 x=np.array(alpha)
 R=d+(r-d)*x**(a-1);W=x**a;G=g0*(R/r)**b
 E=-S*x
 aa=[]
 for t in range(2):
    H=[t,1-t,t,1-t]
    i=0;m=0
    while i<4:
      p,h,A,B=1,1,0,0
      C=1e50;z=None
      for j in range(i,4):
        if j>i:
           p*=R[H[j]];h*=G[H[j]]
        A+=W[H[j]]*Y[j]/p;B+=h/p
        if A/B<C:C=A/B;z=j
      q=0
      for j in range(i,z+1):
        if j>i:C*=G[H[j]]
        q=R[H[j]]*q+W[H[j]]*Y[j]-C
        E[1-H[j]]+=q;aa.append(q)
      i=z+1
 return np.array(aa) if assets else E
def sol(h,u0=(1,.1163),pr=False):
 def f(z):return eq(z[0]*np.array([1+h,1-h]),z[1])
 o=so.root(f,u0)
 c,b=o.x
 A=c*np.array([1+h,1-h])
 if pr: print('h,%11.7f c %9.7f b %.11f maxr %.3g'%(h,c,b,np.abs(f(o.x)).max()),np.round(eq(A,b,True),7))
 return o
if __name__=='__main__':
 v=(1,.1163)
 for h in np.r_[.001,.003,.006,.009,np.arange(.01,.4,.01)]:
    o=sol(h,v,True);v=o.x
