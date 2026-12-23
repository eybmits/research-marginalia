"""Table S1. Usage: step_attack.py N K
Tries to violate the one-step bound of Lemma S4 with arbitrary (mixed) x and answers Y_j, by gradient-free ascent: alternate Y_j = mean of the wins, x = mean of the pulled-back wins."""
import sys,numpy as np; 
N,K=int(sys.argv[1]),int(sys.argv[2]); rng=np.random.default_rng(N*1000+K)
def haar(M): z=rng.normal(size=(M,N,N))+1j*rng.normal(size=(M,N,N)); q,r=np.linalg.qr(z); d=np.einsum('mii->mi',r); return q*(d/abs(d))[:,None,:]
def nz(a): a=(a+a.conj().swapaxes(-1,-2))/2; a=a-np.trace(a,axis1=-2,axis2=-1)[...,None,None]*np.eye(N)/N; return a/np.linalg.norm(a,axis=(-2,-1))[...,None,None]
M=12000 if N<=4 else 5000; best=0
for s in range(5):
    x=nz(rng.normal(size=(N,N))+1j*rng.normal(size=(N,N))) if s%2 else nz(np.diag([1.]+[0]*(N-1)).astype(complex)); Y=nz(rng.normal(size=(K,N,N))+1j*rng.normal(size=(K,N,N)))
    for it in range(25):
        w=haar(M); r=w@x@w.conj().swapaxes(1,2); o=np.einsum('mab,kba->mk',r,Y).real; j=o.argmax(1); A=np.zeros((K,N,N),complex); np.add.at(A,j,r); g=np.linalg.norm(A,axis=(1,2))>0; Y[g]=nz(A[g]); B=(w.conj().swapaxes(1,2)@Y[j]@w).mean(0); x=nz(B)
    w=haar(3*M); v=np.einsum('mab,kba->mk',w@x@w.conj().swapaxes(1,2),Y).real.max(1); best=max(best,v.mean()-2*v.std()/len(v)**.5)
eta=(2*(N/(N+1))**N/K)**(1/(N-1)); print(f'N={N} K={K:3d}: best loss per step found {1-best:.4f}, proven minimum {eta:.4f}  (loss of ideal round cells: {K**(-1/(N-1)):.4f})',flush=True)
