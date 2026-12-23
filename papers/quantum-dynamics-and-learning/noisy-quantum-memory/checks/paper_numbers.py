"""Tables 1 and 2. Part 1: constants and the worth of the memory. Part 2: the trained learner, exact Markov chain."""
import numpy as np, math
from fractions import Fraction as F
def aN(N): return (2*(N/(N+1))**N)**(1/(N-1))
def Eabs(n):                       # E|tau| for tau = sum_i sigma_i <Z_i>/sqrt n, psi Haar
    N=2**n; c=[n-2*bin(k).count('1') for k in range(N)]; pos=[x for x in c if x>0]
    x,w=np.polynomial.legendre.leggauss(400); th=(x+1)*np.pi/4; w=w*np.pi/4; t=np.tan(th)
    phi=np.ones_like(t)
    for v in pos: phi/=1+(v*t)**2
    return 2/np.pi*np.sum(w*(1-phi)/np.sin(th)**2)/N/math.sqrt(n)
def right(p,C,m):                  # walk +-1 with P(+)=p, absorbed at +-C, m odd steps; P(final position > 0)
    v=np.zeros(2*C+1); v[C]=1
    for _ in range(m):
        q=np.zeros_like(v); q[0]=v[0]; q[-1]=v[-1]; q[2:]+=p*v[1:-1]; q[:-2]+=(1-p)*v[1:-1]; v=q
    return v[C+1:].sum()+.5*v[C]
if __name__=='__main__':
    print('N  a_N  b_N=Gamma(2+s)  low offset  high offset (bits)')
    for n in (1,2,3,5,10,20,30):
        N=2**n; s=1/(N-1); lb=math.lgamma(2+s)
        print(n, round(aN(N),4), round(math.exp(lb),4), round((N-1)*math.log2(aN(N)) if n<20 else (1+N*math.log2(N/(N+1))),3), round((N-1)*lb/math.log(2) if n<20 else (1-0.5772156649)/math.log(2),3), [round((N-1)*math.log2(1/e),1) for e in (1e-2,1e-3,1e-4)])
    print('n eps T | E|tau| bias | C m seqs L-bits total | exact score S  ceiling s/sqrt(N+1) | classical bits needed B(S) | cap at same bits, cap at 2x bits')
    for n in (1,2,3,4):
        for eps in (1e-2,1e-3):
            N=2**n; T=round(1/eps); s=(1-eps)**T; e=Eabs(n); p=.5+s*e/math.sqrt(n)/2; best=None
            for C in range(3,80):
                m=2*int(C/(2*p-1)*.75)+1; r=right(p,C,m); S=(2*r-1)*s/math.sqrt(N+1)
                if 2*r-1>=0.95: break
            L=2**(n-1)*(2*C+1); b=n+math.log2(L); B=(N-1)*math.log2(aN(N)/(1-S**(1/(T-1))))
            cap=lambda bits:(1-aN(N)*2**(-bits/(N-1)))**(T-1)
            print(n,eps,T,'|',round(e,5),F(e*math.sqrt(n)).limit_denominator(5000),round(2*p-1,4),'|',C,m,n*m,round(math.log2(L),2),round(b,2),'|',round(S,4),round(s/math.sqrt(N+1),4),'|',round(B,2),'| %.4g %.4g'%(cap(b),cap(2*b)))
