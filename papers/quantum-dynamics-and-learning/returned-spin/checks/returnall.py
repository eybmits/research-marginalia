# Quantum side. Any spin-conserving environment of m hidden spins, mixed start, any coupling (even changing in time):
#   sum_{i<j<=L} Tr G(i->j) >= sum_j (3-g0_j) - 6m, outputs white.  Direct simulation of a finite stream of L qubits.
import numpy as np,scipy.linalg as sl
from echo import P,op
r=np.random.default_rng(2)
def H(m,kind):
    e=[(i,i+1) for i in range(m)] if kind=='chain' else [(0,i) for i in range(1,m+1)] if kind=='star' else [(i,j) for i in range(m+1) for j in range(i)]
    J=[1. if kind=='chain' else r.normal() for _ in e]                 # one strength per bond: total spin is conserved
    return sum(J[q]*op(p,i,m+1)@op(p,j,m+1) for q,(i,j) in enumerate(e) for p in P)
def stream(Us,m):                                                     # polarise every input: x accumulates the response of the memory
    D=2**m;tot=g0=0
    for a in P:
        x=np.zeros((D,D),complex)
        for U in Us:
            f=lambda M:(U@M@U.conj().T).reshape(2,D,2,D)
            A=f(np.kron(a/2,np.eye(D)/D));B=f(np.kron(np.eye(2)/2,x));g0+=np.einsum('aibi,ba->',A,a).real;tot+=np.einsum('aibi,ba->',B,a).real;x=np.einsum('aiaj->ij',A+B)
    return tot,g0
L=400
for m,kind,t in((1,'chain',.8),(1,'chain',.3),(1,'chain',.1),(4,'chain',.8),(4,'chain',.2),(4,'star',.4),(4,'all-to-all',.4),(5,'chain',.5)):
    U=sl.expm(-1j*t*H(m,kind));tot,g0=stream([U]*L,m);ab=3*L-g0
    print(f'{kind:10s} m={m} t={t}: absorbed/qubit {ab/L:.4f}  returned/absorbed {tot/ab:.3f}  guaranteed >= {1-6*m/ab:.3f}  classical limit 0.5',flush=True)
hs=[sl.expm(-1j*r.uniform(.1,1)*H(4,'all-to-all')) for _ in range(L)];tot,g0=stream(hs,4);ab=3*L-g0;print(f'random in time, m=4: returned/absorbed {tot/ab:.3f} guaranteed {1-24/ab:.3f}')
