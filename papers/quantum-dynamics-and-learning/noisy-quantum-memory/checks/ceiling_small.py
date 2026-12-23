"""Theorem S12, short chains. Usage: ceiling_small.py qubits gamma a mu lambda (the paper uses 1 6 3 3)
Checks the one-layer inequality of the proof as a matrix inequality over ALL operators on n qubits.
Claim:  Phi_before - gamma*Alive - E_gates[Phi_after]  is positive semidefinite, for both kinds of layer."""
import sys, itertools, numpy as np
n=int(sys.argv[1]); D=4**n; gam,ga,mu,lam=map(float,sys.argv[2:6])
strings=np.array(list(itertools.product(range(4),repeat=n)))          # 0 I, 1 X, 2 Y, 3 Z ; site 1 = column 0
def yidx(site,layer): return site if (site%2==1)==(layer=='odd') else site-1      # first site of the pair containing `site` (1-based)
def forms(layer):
    F=np.zeros((D,D)); alive=np.zeros(D); groups={}
    for k,s in enumerate(strings):
        nz=np.flatnonzero(s)
        if len(nz)==0: continue
        l=nz[0]+1; y=yidx(l,layer)
        if y<1: continue
        alive[k]=1; F[k,k]+=mu*y*y+lam*y
        if s[l-1]==3:
            Y=yidx(nz[1]+1,layer) if len(nz)>1 else None
            if Y is None or Y>y: e=s.copy(); e[l-1]=0; groups.setdefault((tuple(e),Y),[]).append((k,y))
    for (e,Y),v in groups.items():
        for k,y in v:
            for k2,y2 in v: F[k,k2]+=ga*(min(y,y2)-(y*y2/Y if Y else 0))
    return F,alive
P=[np.eye(2),np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1])]
pauli=np.array([np.kron(P[a],P[b]).reshape(16)/2 for a in range(4) for b in range(4)])        # rows: normalised Pauli pairs
E=lambda a,b: np.eye(16)[4*a+b].astype(complex)                                                 # |a><b|, a in 00,01,10,11
d=[E(i,i) for i in range(4)]; I2=sum(d)/2; ep=(d[0]-d[3])/2**.5; e2=(d[0]-d[1]-d[2]+d[3])/2
irr=[('triv',[I2,ep,e2]),('N',[(d[2]-d[1])/2**.5,(E(1,2)+E(2,1))/2**.5,1j*(E(1,2)-E(2,1))/2**.5]),('10',[E(1,0),E(2,0)]),('01',[E(0,1),E(0,2)]),('31',[E(3,1),E(3,2)]),('13',[E(1,3),E(2,3)]),('30',[E(3,0)]),('03',[E(0,3)])]
B=np.array([v for _,vs in irr for v in vs]); U=B.conj()@pauli.T; assert np.allclose(U@U.conj().T,np.eye(16))   # coords in irrep basis = U * Pauli coords
def twirl(F,i):                                                        # average of the form over the random gate on sites i,i+1 (0-based)
    a,b=4**i,4**(n-i-2); T=F.reshape(a,16,b,a,16,b); T=np.einsum('px,aybcxd->aybcpd',U,T,optimize=True); T=np.einsum('qy,aybcpd->aqbcpd',U.conj(),T,optimize=True)
    O=np.zeros_like(T); k=0
    for name,vs in irr:
        m=len(vs); s=slice(k,k+m); k+=m
        if name=='triv': O[:,s,:,:,s,:]=T[:,s,:,:,s,:]
        else:
            t=np.einsum('aibcid->abcd',T[:,s,:,:,s,:])/m
            for r in range(s.start,s.stop): O[:,r,:,:,r,:]=t
    O=np.einsum('px,aybcpd->aybcxd',U.conj(),O,optimize=True); O=np.einsum('qy,aqbcpd->aybcpd',U,O,optimize=True); return O.reshape(D,D)
Fo,Ao=forms('odd'); Fe,Ae=forms('even')
keep=(strings[:,0]==0).astype(float); Fo_reset=Fo*keep[:,None]*keep[None,:]
for name,F0,A0,F1,start in (('odd layer',Fo,Ao,Fe,0),('even layer + reset',Fe,Ae,Fo_reset,1)):
    T=F1.astype(complex)
    for i in range(start,n-1,2): T=twirl(T,i)
    M=F0-gam*np.diag(A0)-T; idx=np.flatnonzero(A0); M=M[np.ix_(idx,idx)]; assert abs(M-M.conj().T).max()<1e-10
    out=T[np.ix_(np.flatnonzero(A0==0),np.flatnonzero(A0==0))]; w=np.linalg.eigvalsh(M)
    print(f'n={n} {name}: smallest eigenvalue {w[0]:+.4f}  (>=0 means the inequality holds)   dead strings contribute {abs(out).max():.1e}')
