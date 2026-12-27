from compute import *
import compute as p
def eig(b,u,v):
 a,r,d,S,Y,g0=p.a,p.r,p.d,p.S,p.Y,p.g0
 def f(z):
    x0,u,v,x1,x2,x3=z
    x=np.array([x0,x1,x2,x3])
    R=d+(r-d)*x**(a-1);W=x**a
    P=np.cumprod(R)/R[0];H=np.cumprod(g0*(R/r)**b)/g0/(R[0]/r)**b
    s=[]
    for i,q in enumerate([0,u,v]):
        c=(R[0]*q+sum(Y[i:]*W[:4-i]/P[:4-i]))/sum(H[:4-i]/P[:4-i])
        s.append(R[0]*q+Y[i]-c+Y[i]*(W[0]-1))
    return np.array([x1,s[0],s[1],x2,sum(s)-S*x1])
 z=np.array([1,u,v,1,1,1])
 J=np.column_stack([f(z+1e-15j*j).imag/1e-15 for j in np.eye(6)])
 D=J[:,:-1];D[-1]/=-J[-1,-1];D[:-1]+=J[:-1,-1:]*D[-1]
 return np.linalg.eigvals(D)
def check(u,v,w):
 p.setp(u,v,w)
 a,r,d,S,Y,g0=p.a,p.r,p.d,p.S,p.Y,p.g0
 if min(Y)<1e-7 or g0*p.Yz>=1 or g0**4>=p.Yz:return
 z=1e-10j
 x=np.array([1+z,1-z])
 l,m=[eq(x,b)[0].imag/1e-10 for b in (0,1)]
 b=l/(l-m)
 if b<0 or b>.45 or r**b<g0:return
 er=-eq(np.array([1+z,1+z]),b)[0].imag/1e-10
 if er<=0:return
 h=min(.0003,u/5,v/5)
 o=sol(h,(1,b));b2=o.x[1]
 if np.max(abs(o.fun))>1e-12 or min(eq(o.x[0]*np.array([1+h,1-h]),b2,True)[[0,1,2,4,5,6]])<=0:return
 if b2<b:return
 ev=eig(b2,u,v)
 if sum(abs(ev)>1)!=2:return
 print('FOUND',r,d,g0,p.Yz,u,v,w,'b',b,'cubic',(b2-b)/h**2, 'margin', er,ev,flush=True)
 return True
if __name__=='__main__':
 np.random.seed(987)
 n=0
 for i in range(50000):
    p.r=np.random.choice([.15,.2,.25,.3,.35,.4,.5,.6])
    p.d=p.r*10**np.random.uniform(-2,-.2)
    p.Yz=np.random.choice([.25,.5,.75,1.25,1.5,2])
    p.g0=p.r*10**np.random.uniform(-.3,.3)
    w=p.g0**3/p.r*np.random.uniform(.2,.94)
    u=w*10**np.random.uniform(-2.2,-.3); v=w*10**np.random.uniform(-2.2,-.3)
    if check(u,v,w):n+=1
    if n>=12:break
