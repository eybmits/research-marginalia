"""Theorem S11. Exact checks (Fractions) of the two memory laws for a brickwork reservoir with input on qubit 1.
U(1) gates:  charge part after j steps, after the reset of qubit 1:  Gram_jk = Cat(j+k-1)/(2*4^(j+k-1)).
Haar gates:  E M(j) = survival of a biased walk (right 1/5, left 4/5) killed at -1, 2j-1 moves."""
from fractions import Fraction as F
from math import comb, pi, sqrt
import numpy as np
cat=lambda n: comb(2*n,n)//(n+1)
def charge(J,L):
    m=[F(0)]*L; m[0]=F(1); out=[]
    for j in range(J):
        for par in (0,1):
            for i in range(par,L-1,2): a=(m[i]+m[i+1])/2; m[i]=m[i+1]=a
        m[0]=F(0); out.append(list(m))
    return out
J=14; g=charge(J,2*J+4); bad=0
for j in range(1,J+1):
    for k in range(1,J+1):
        bad+= sum(a*b for a,b in zip(g[j-1],g[k-1]))!=F(cat(j+k-1),2*4**(j+k-1))
print('Catalan Gram matrix, mismatches out of',J*J,':',bad)
# Haar: exact Markov chain on identity / non-identity strings, small L with light cone inside
def haar(J,L):
    p={1:F(1)}; out=[]                       # bit x set = non-identity on site x
    for j in range(J):
        for par in (0,1):
            for i in range(par,L-1,2):
                q={}
                for s,w in p.items():
                    b=(s>>i)&3
                    if b==0: q[s]=q.get(s,0)+w; continue
                    r=s&~(3<<i)
                    for nb,pr in ((1,F(3,15)),(2,F(3,15)),(3,F(9,15))): t=r|(nb<<i); q[t]=q.get(t,0)+w*pr
                p=q
        p={s:w for s,w in p.items() if not s&1}; out.append(sum(p.values()))
    return out
def surv(N):
    return sum((comb(N,(N-b)//2)-(comb(N,(N-b)//2-1) if b<N else 0))*F(1,5)**((N+b)//2)*F(4,5)**((N-b)//2) for b in range(N%2,N+1,2))
h=haar(5,12); print('Haar survival law, matches:',[h[j]==surv(2*j+1) for j in range(5)])
print('  j   charge M(j)   j^1.5*M   Haar E M(j)  ratio to previous')
prev=None
for j in (1,2,5,10,20,50,100,200):
    N=2*j-1; c=float(F(cat(N),2*4**N)); s=float(surv(N)); print(f'{j:4d}  {c:.4e}   {c*j**1.5:.4f}    {s:.3e}   per-step {float(surv(N+2)/surv(N)):.4f}')
print('limits: j^1.5 M ->',1/(2*sqrt(pi)*2**1.5),'; Haar per-step -> 0.64')
# number of past inputs resolvable at shot budget S: eigenvalues of the Catalan-Hankel Gram matrix
K=1500; idx=np.arange(1,K+1); lc=np.zeros(2*K+1); lc[0]=1
for n in range(1,2*K+1): lc[n]=lc[n-1]*(2*n-1)/(2*n+2)
A=.5*lc[idx[:,None]+idx[None,:]-1]; ev=np.linalg.eigvalsh(A)[::-1]
print('eigenvalues',['%.2e'%x for x in ev[:14]])
for S in (1e2,1e3,1e4,1e5,1e6,1e8,1e10):
    a=np.maximum(ev,0); print(f'S={S:.0e}: longest single delay with S*M>1: {int((S/(4*sqrt(2*pi)))**(2/3)):>8d}   total capacity {np.sum(S*a/(1+S*a)):.2f}   (ln S)^2/pi^2 = {np.log(S)**2/pi**2:.2f}')
