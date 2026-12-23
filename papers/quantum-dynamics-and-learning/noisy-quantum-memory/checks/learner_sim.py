"""Theorem 9, gate by gate. Usage: learner_sim.py qubits T eps C m learners tests seed
 every sequence is new, noise is applied after every gate, the learner is the counter of the paper."""
import sys, numpy as np, math
from paper_numbers import Eabs,right
n,T,eps,C,m,learners,ntest=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),*map(int,sys.argv[4:8]); N=2**n; rng=np.random.default_rng(int(sys.argv[8]))
def haar(B):
    A=rng.normal(size=(B,N,N))+1j*rng.normal(size=(B,N,N))
    for j in range(N):
        for i in range(j): A[:,:,j]-=np.einsum('bi,bi->b',A[:,:,i].conj(),A[:,:,j])[:,None]*A[:,:,i]
        A[:,:,j]/=np.linalg.norm(A[:,:,j],axis=1)[:,None]
    return A
tot=learners*n*m+ntest; psi=np.zeros((tot,N),complex); psi[:,0]=1; dev=psi.copy()
for t in range(T):
    G=haar(tot); psi=np.einsum('bij,bj->bi',G,psi); dev=np.einsum('bij,bj->bi',G,dev)
    hit=rng.random(tot)<eps; k=rng.integers(0,N,hit.sum()); dev[hit]=np.eye(N)[k]
P=abs(dev)**2; y=(np.cumsum(P,1)<rng.random(tot)[:,None]*P.sum(1)[:,None]).sum(1).clip(0,N-1)
Z=np.array([[1-2*((k>>i)&1) for i in range(n)] for k in range(N)]); z=Z[y]; ex=abs(psi)**2@Z
sg=rng.choice([-1,1],size=(learners,n)); s=(1-eps)**T; sc=[]
for l in range(learners):
    est=np.zeros(n)
    for a in range(n):
        i=l*n*m+a*m; x=z[i:i+m,a]*np.sign(ex[i:i+m]@sg[l]); c=0
        for v in x:
            c+=int(v)
            if abs(c)==C: break
        est[a]=np.sign(c)
    tau=ex[-ntest:]@sg[l]/math.sqrt(n); pr=z[-ntest:]@est/math.sqrt(n); sc.append(np.mean(pr*tau)*math.sqrt(N+1))
p=.5+s*Eabs(n)/math.sqrt(n)/2; S=(2*right(p,C,m)-1)*s/math.sqrt(N+1)
print(f'n={n} T={T} eps={eps} C={C} m={m}: simulated score {np.mean(sc):.4f} +- {np.hypot(np.std(sc,ddof=1)/learners**.5,1/ntest**.5):.4f}  exact {S:.4f}   ideal readout {np.mean((z[-ntest:]*ex[-ntest:]).mean(1))*(N+1)/math.sqrt(N+1):.4f} vs {s/math.sqrt(N+1):.4f}')
