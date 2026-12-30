# Holevo information of memory about the past <= log2 of (sum over pasts of playback success) for a biased, noisy chain.
import numpy as np,itertools
from check import *
n=4;b=.6;gA=np.diag([.8,.2]).astype(complex);sig=[pure(0),pure(np.pi)];p=[.8,.2];M=lind(u1(n),2.,[np.sqrt(.02)*op(n,{i:Z}) for i in range(n)])
E=lambda a,R:trA(M(np.kron(sig[a],R)));pi=gA
for _ in range(n-2):pi=np.kron(pi,gA)
S=lambda r:-sum(x*np.log2(x) for x in np.linalg.eigvalsh(r) if x>1e-15);ih=pw(pi,-.5)
for L in(1,2,3,4,6):
    chi=S(pi);s=0
    for u in itertools.product((0,1),repeat=L):
        R=pi
        for a in reversed(u):R=E(a,R)
        q=np.prod([p[a] for a in u]);chi-=q*S(R);s+=q*np.trace(R@ih@R@ih).real
    print(f'L={L}: Holevo {chi:.4f} <= log2 playback sum {np.log2(s):.4f} bits')
# Haar average of the kernel recursion K' = a + b Tr(ss') K
rng=np.random.default_rng(1)
for D in(8,32):
    r=[];s=[pure(.3),pure(1.7)]
    for _ in range(300):
        A=rng.normal(size=(2*D,2*D))+1j*rng.normal(size=(2*D,2*D));Q,T=np.linalg.qr(A);Q=Q*(np.diag(T)/abs(np.diag(T)));x=np.eye(D)/D;y=x.copy();ks=[]
        for q in range(3):x,y=trA(Q@np.kron(s[0],x)@Q.conj().T),trA(Q@np.kron(s[1],y)@Q.conj().T);ks.append(D*np.trace(x@y).real)
        r.append(ks)
    k=np.trace(s[0]@s[1]).real;c=[1.]
    for q in range(3):c.append(.75+.5*k*c[-1])
    print(f'Haar D={D}: simulated {np.mean(r,0).round(4)}, recursion 3/4+Tr(ss\')K/2: {np.round(c[1:],4)}')
