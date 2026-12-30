# Points raised in review. (1) classical records can be copied: R/A>1/2 with noisy outputs. (2) finite-stream ratio of the chain. (3) XY contact: measurement does not matter.
import numpy as np,itertools,scipy.linalg as sl
from data import heis,echoes,P
def copier(N,M,d):                                                     # measure N spins along z, then damp each of M spins (strength d) towards the majority sign
    A=2*N+M*(3-2*np.sqrt(1-d)-(1-d));R=XX=0
    for z in itertools.product((-1,1),repeat=N):
        s=np.sign(sum(z));w=2.**-N;R+=w*sum(z)*s*d*M;XX+=w*(2*sum(z)*s*d*M+M*(M-1)*d*d)
    return A,R,XX
if __name__=='__main__':
    for N,M in((3,60),(5,120),(7,150)):
        A,R,X=copier(N,M,.3);print(f'copied record N={N} M={M}: A={A:.1f} R={R:.1f} X={X:.0f} R/A={R/A:.2f}; Theorem 1 margin A+X-2R={A+X-2*R:.1f}')
    for c in(0,1):
        g0,g,_=echoes(heis(4,.8),400,c);r=[sum((L-t)*g[t-1] for t in range(1,L))/(L*(3-g0)) for L in range(1,401)];f=[L+1 for L,x in enumerate(r) if x>.5]
        print(f'chain, measured={c}: R/A at L=9 {r[8]:.3f}, 20 {r[19]:.3f}, 60 {r[59]:.3f}, 400 {r[399]:.3f}; first L above 1/2:',f[0] if f else None)
    X,Y,Z=P
    for th in(.4,1.2,np.pi/2):
        U=sl.expm(-1j*th*(np.kron(X,X)+np.kron(Y,Y))/2);v=[(lambda e:e[1].sum()/(3-e[0]))(echoes(U,3000,c)) for c in(0,1)];print(f'XY theta={th:.2f}: R/A coherent {v[0]:.4f}, measured {v[1]:.4f}')
