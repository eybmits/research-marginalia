# Measurement cost of the squared memory F_jj = D Tr(rho^2)-1 of ONE pure +-z input j steps ago (all other inputs random), hidden memory of m=n-1 qubits.
#  playback: send s=+-1, wait, read Z of the discarded qubit 2j steps later; mean of s*z = g(2j) = F_jj - 2|x_j^-|^2.  One copy, memory untouched.
#  swap test on two copies of the memory: outcome +-1 with mean Tr(rho^2)=(1+F_jj)/D.
# Monte Carlo of both estimators at a fixed number of shots, plus shots needed for 10% error (variance formula).
import numpy as np,scipy.linalg as sl,sys
from check import op,u1,ising,Z,trA
rng=np.random.default_rng(0);j=4
for nm,mk,t in(('U(1) chain + fields',lambda n:u1(n,1.),2.),('Ising chain',ising,1.5)):
    for n in(3,4,5,6,7,8,9):
        D=2**(n-1);w,V=np.linalg.eigh(mk(n));U=(V*np.exp(-1j*w*t))@V.conj().T;x=np.kron(Z,np.eye(D))/(2*D);g=[]
        for s in range(1,2*j+1):
            y=U@x@U.conj().T;g.append(np.trace(np.kron(Z,np.eye(D))@y).real);b=trA(y)
            if s==j:F=D*np.linalg.norm(b)**2;H=D*np.linalg.norm(b.imag)**2
            x=np.kron(np.eye(2)/2,b)
        G=g[-1];N=10**6;pb=2*rng.binomial(N,(1+G)/2,2000)/N-1;sw=D*(2*rng.binomial(N,(1+(1+F)/D)/2,2000)/N-1)-1
        print(f'{nm:20s} memory qubits {n-1}: F={F:.4f} hidden {H/F:.2f} g(2j)={G:.4f} (identity err {abs(F-2*H-G):.0e}) | 1e6 shots: playback {pb.mean():.4f}+-{pb.std():.4f}, swap {sw.mean():.3f}+-{sw.std():.3f} | shots for 10%: playback {100*(1-G*G)/G**2:.1e}, swap {100*(D*D-(1+F)**2)/F**2:.1e}',flush=True)
