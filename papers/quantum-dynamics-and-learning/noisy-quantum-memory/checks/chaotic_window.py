"""Proposition S9. Usage: chaotic_window.py qubits draws
Typical chaotic reservoir with the usual erase-and-write: how well does a machine that knows only the last l inputs reproduce the output?
Claim (average over fresh 2-design gates): mean square error / output variance <= 2^(1-l)/V for every n; V=1-(pi/4)^2 for uniform amplitude-encoded inputs."""
import sys,numpy as np
n,draws=int(sys.argv[1]),int(sys.argv[2]); rng=np.random.default_rng(n); d=2**n; ns=48; V=1-(np.pi/4)**2; T=24
def haar(d):
    q,r=np.linalg.qr(rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))); return q*(np.diag(r)/abs(np.diag(r)))
def write(rho,x):
    D=d//2; red=rho[:,:D,:D]+rho[:,D:,D:]; a=np.stack([np.sqrt(1-x),np.sqrt(x)],1); psi=a[:,:,None]*a[:,None,:]
    return np.einsum('sij,skl->sikjl',psi,red).reshape(-1,d,d)
ls=[2,4,6,8,10]; E={l:[] for l in ls}; var=[]; pur=[]
for g in range(draws):
    rho=np.broadcast_to(np.eye(d)[0:1].T@np.eye(d)[0:1],(ns,d,d)).astype(complex); W={}
    for t in range(T):
        x=rng.random(ns); u=haar(d)
        for l in ls:
            if t==T-l: W[l]=np.broadcast_to(np.eye(d)/d,(ns,d,d)).astype(complex)
        rho=u@write(rho,x)@u.conj().T
        for l in W: W[l]=u@write(W[l],x)@u.conj().T
    z=np.r_[np.ones(d//2),-np.ones(d//2)]; out=lambda M:np.einsum('sii,i->s',M,z).real
    f=out(rho); var.append(f.var(ddof=1)); pur.append((abs(rho)**2).sum((1,2)).mean()*d)
    for l in ls: E[l].append(((out(W[l])-f)**2).mean())
v=np.mean(var); print(f'n={n}: output variance {v:.2e}, purity*2^n {np.mean(pur):.2f} (theory 3) | '+' '.join(f'l={l}: {np.mean(E[l])/v:.4f} (bound {2**(1-l)/V:.4f})' for l in ls))
