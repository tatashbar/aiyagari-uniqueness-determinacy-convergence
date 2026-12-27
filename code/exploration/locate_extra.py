import mpmath as m
m.mp.dps=55
a=m.mpf(4)/2741;b=m.mpf('.0924')
e=list(map(m.mpf,['1.001','.2008','.0618','.0036']))
def f(X,Y,w=True):
    x=[X,Y];W=[i**a for i in x]
    R=[m.mpf('.1')*(1+i**(a-1)) for i in x]
    G=[m.mpf('.2')*(5*i)**b for i in R]
    E=[-m.mpf('.024')*i for i in x]
    for t in [0,1]:
        i=int(w and not t)
        P=Q=1;s=h=0
        for j in range(i,4):
            k=(t+j)%2;s+=W[k]*e[j]/P; h+=Q/P; P*=R[1-k];Q*=G[1-k]
        c=s/h;A=0
        for j in range(i,3):
            k=(t+j)%2;A=R[k]*A+W[k]*e[j]-c; E[1-k]+=A;c*=G[1-k]
    return E
for fun,start in [(f,(1.02147,.97618)),(lambda x,y:f(x,y,False),(1.01355,.98552)),(lambda x,y:f(x,y,False),(1,1))]:
    X=m.findroot(fun,start);M=m.jacobian(fun,X)
    print(X,M,M**(-1),m.det(M),sep='\n')
