'''Exact verification of finite-support periodic equilibria, no numerical tolerances.
Input example via --self-test; JSON values must be integers or rational strings.
For stationary regression tests use verify(data, require_cycle=False).
'''
import json, sys
from fractions import Fraction as F
from collections import defaultdict
if hasattr(sys, "set_int_max_str_digits"): sys.set_int_max_str_digits(0)

def check(cond,msg):
    if not cond: raise ValueError(msg)

def rat(x):
    check(type(x) in (int,str),'inexact or nonnumeric input')
    return F(x)

def verify(d,require_cycle=True):
    beta,alpha,delta,A=map(rat,[d['beta'],d['alpha'],d['delta'],d['A']]); gamma=d['gamma']
    check(0<beta<1 and 0<alpha<1 and 0<=delta<=1 and A>0,'invalid economic parameters')
    check(type(gamma)==int and gamma>0,'gamma must be positive integer in this checker')
    e=list(map(rat,d['e'])); n=len(e); P=[list(map(rat,row)) for row in d['P']]
    check(n>0 and all(x>0 for x in e),'positive productivity required')
    check(len(P)==n and all(len(row)==n and min(row)>=0 and sum(row)==1 for row in P),'invalid transition matrix')
    # Boolean positive-power test: finite chains are primitive iff P^m>0 for some m <= (n-1)^2+1, or m=1 if n=1.
    adj=[[p>0 for p in row] for row in P]; Q=[[i==j for j in range(n)] for i in range(n)]
    for t in range(max(1,(n-1)**2+1)):
        Q=[[any(Q[i][k] and adj[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
        if all(all(row) for row in Q): break
    else: raise ValueError('chain not verified primitive')
    phase=d['phase']; p=len(phase); check(p>=2 or not require_cycle,'need at least two phases'); S=[]; K=[]; R=[]; W=[]; marg=[]
    for t,item in enumerate(phase):
        z=rat(item['z']); check(z>0,'positive capital root required')
        rows={}; masses=[F(0)]*n
        for s,a,m,b in item['atoms']:
            check(type(s)==int and 0<=s<n,'bad productivity index')
            a,m,b=map(rat,[a,m,b]); check(a>=0 and b>=0 and m>0,'invalid asset or mass')
            check((s,a) not in rows,'duplicate atom'); rows[s,a]=(m,b); masses[s]+=m
        k=sum(m*a for (s,a),(m,b) in rows.items()); L=sum(masses[i]*e[i] for i in range(n))
        check(sum(masses)==1 and L==1,'mass or normalized labor mismatch'); check(k==z**alpha.denominator,'capital-price mismatch')
        f=A*z**alpha.numerator; R.append(1-delta+alpha*f/k); W.append((1-alpha)*f); K.append(k); S.append(rows); marg.append(masses)
    check(all(x==marg[0] for x in marg),'aggregate productivity not stationary')
    C=[]
    for t in range(p):
        row={key:R[t]*key[1]+W[t]*e[key[0]]-b for key,(m,b) in S[t].items()}
        check(all(c>0 for c in row.values()),'nonpositive consumption'); C.append(row)
    for t in range(p):
        u=(t+1)%p; nxt=defaultdict(F)
        for (s,a),(m,b) in S[t].items():
            rhs=F(0)
            for j,prob in enumerate(P[s]):
                if prob==0: continue
                check((j,b) in S[u],f'missing successor at phase {t}')
                nxt[j,b]+=m*prob; rhs+=prob/C[u][j,b]**gamma
            gap=C[t][s,a]**(-gamma)-beta*R[u]*rhs
            check(gap>=0 and (b==0 or gap==0),f'Euler/complementarity failure at phase {t}, state {(s,a)}, gap {gap}')
        check(dict(nxt)=={key:m for key,(m,b) in S[u].items()},f'distribution mismatch at phase {t}')
    amp=max(K)-min(K); check(amp>0 or not require_cycle,'constant capital')
    return {'capital':list(map(str,K)), 'amplitude':str(amp),'period':p,'atom_counts':list(map(len,S))}

def selftest():
    import copy
    d={'beta':'1/2','alpha':'1/2','delta':1,'A':4,'gamma':2,'e':[1],'P':[[1]],'phase':[{'z':1,'atoms':[[0,1,1,1]]}]}
    check(verify(d,False)['amplitude']=='0','valid stationary failed')
    for change in ('amplitude','Euler','mass','closure'):
        x=copy.deepcopy(d)
        if change=='amplitude': x['phase']*=2
        if change=='Euler': x['beta']='1/3'
        if change=='mass': x['phase'][0]['atoms'][0][2]='1/2'
        if change=='closure': x['phase'][0]['atoms'][0][3]='1/2'
        try: verify(x, change=='amplitude')
        except ValueError: pass
        else: raise RuntimeError('bad regression accepted: '+change)
    print('PASS: exact stationary positive control and four negative controls; no cycle claimed')

if __name__=='__main__':
    if len(sys.argv)==2 and sys.argv[1]=='--self-test': selftest()
    else:
        result=verify(json.load(open(sys.argv[1])))
        if '--summary' in sys.argv[2:]: print(json.dumps({'verified':True,'capital_approx':[float(F(x)) for x in result['capital']],'amplitude_approx':float(F(result['amplitude'])),'period':result['period'],'atom_counts':result['atom_counts']},indent=2))
        else: print(json.dumps(result,indent=2))
