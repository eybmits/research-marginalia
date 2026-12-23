"""Table S2: the classical machine of Theorem 10, built and scored.
Usage: running_check.py n eps B R K q streams runs seed
Device: n qubits, 4 input symbols, rho -> (1-eps) U_x rho U_x^+ + eps |0><0|, output Tr(Z_1 rho).
eps=0: no forgetting, one run of R*B steps from a known pure state. eps>0: long run, forgetting (1-eps) per step.
Machine: at block ends keep only K labels of q bits (values of its OWN state on K random futures); in between, the raw inputs."""
import sys,numpy as np
n,eps,B,R,K,q,ns,runs,seed=int(sys.argv[1]),float(sys.argv[2]),*map(int,sys.argv[3:])
rng=np.random.default_rng(seed); d=2**n; L=R*B
def haar(d):
    q_,r=np.linalg.qr(rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))); return q_*(np.diag(r)/abs(np.diag(r)))
A=np.kron(np.diag([1,-1]),np.eye(d//2)).astype(complex); sig=np.zeros((d,d),complex); sig[0,0]=1; I=np.eye(d)
dag=lambda M:np.conj(np.swapaxes(M,-1,-2))
def step(rho,U): return (1-eps)*U@rho@dag(U)+eps*sig
def futures(U,K):
    """Heisenberg observables A_l(W), horizon l uniform on 0..L-1, inputs random"""
    l=rng.integers(0,L,K); M=np.broadcast_to(A,(K,d,d)).copy()
    for s in range(L-1):
        m=l>s
        if not m.any(): break
        V=U[rng.integers(0,4,m.sum())]; X=M[m]; M[m]=(1-eps)*dag(V)@X@V+eps*X[:,0,0].real[:,None,None]*I
    return M,l
def reencode(om,U):
    W,_=futures(U,K); lab=np.einsum('kij,sji->sk',W,om).real; h=2.0**(1-q); lab=np.clip((np.floor((lab+1)/h)+.5)*h-1,-1,1)
    G=np.zeros_like(om); av=np.zeros_like(om)
    for k in range(K):
        w,V=np.linalg.eigh(-.5*G); w=np.exp(w-w.max(1,keepdims=True)); w/=w.sum(1,keepdims=True)
        o=(V*w[:,None,:])@dag(V); av+=o/K
        z=np.einsum('ij,sji->s',W[k],o).real; G=G+2*(z-lab[:,k])[:,None,None]*W[k]
    # one-cut error on fresh futures, averaged over horizons
    F,_=futures(U,400); e=np.einsum('kij,sji->sk',F,av-om).real
    return av,(e**2).mean()
err=[];f=[];cut=[]
for r in range(runs):
    U=np.array([haar(d) for _ in range(4)])
    v=rng.normal(size=(ns,d))+1j*rng.normal(size=(ns,d)); v/=np.linalg.norm(v,axis=1,keepdims=True)
    rho=v[:,:,None]*v[:,None,:].conj(); om=rho.copy(); nb=R if eps==0 else 3*R+4
    for j in range(nb):
        for s in range(B):
            if j or s:
                x=rng.integers(0,4,ns); rho=step(rho,U[x]); om=step(om,U[x])
                if s==0: om,c=reencode(om,U); cut.append(c)
            if eps==0 or j>=R+2:
                err.append(np.einsum('ij,sji->s',A,rho-om).real); f.append(np.einsum('ij,sji->s',A,rho).real)
err=np.array(err); f=np.array(f)
eta=np.sqrt(2*np.log(2)*n/K+4.0**-q); tau=0 if eps==0 else -1/np.log(1-eps)
tail=0 if eps==0 else 2*np.exp(-L/tau)/(1-np.exp(-B/tau))
print(f'n={n} eps={eps} B={B} R={R} K={K} q={q}: one-cut rms {np.sqrt(np.mean(cut)):.4f} (worst single {np.sqrt(max(cut)):.4f}) bound {eta:.4f} | running rms {np.sqrt((err**2).mean()):.4f} bound {R*eta+tail:.4f} | signal rms {f.std():.4f}')
