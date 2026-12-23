"""Proof of Proposition S5, decomposition used near the pure pair: T = cc'(1-kS)+sqrt(k)S(cs'X'+sc'X)+ss'Z, |Z-Z0|<=2S, on Haar-random w. Also the second moment of the lattice E6* (Remark 6)."""
import numpy as np
rng=np.random.default_rng(5)
def haar(n): q,r=np.linalg.qr(rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))); return q*(np.diag(r)/abs(np.diag(r)))
err=0; gap=-9; low=9
for N in (3,4,6,9):
    k=N/(N-1); P=np.sqrt(k)*(np.diag([1.]+[0]*(N-1))-np.eye(N)/N)
    for _ in range(3000):
        def h(): a=rng.normal(size=N-1); a-=a.mean(); return np.r_[0,a/np.linalg.norm(a)]
        a,b=rng.uniform(0,1.5,2); hx,hy=h(),h(); x=np.cos(a)*P+np.sin(a)*np.diag(hx); y=np.cos(b)*P+np.sin(b)*np.diag(hy)
        u,up=haar(N-1),haar(N-1); S=rng.beta(N-1,1) if rng.random()<.5 else rng.uniform()**3; W=np.eye(N,dtype=complex); W[:2,:2]=[[np.sqrt(1-S),-np.sqrt(S)],[np.sqrt(S),np.sqrt(1-S)]]
        U=np.eye(N,dtype=complex); U[1:,1:]=u; Up=np.eye(N,dtype=complex); Up[1:,1:]=up; w=U@W@Up; T=np.trace(x@w@y@w.conj().T).real
        H=u.conj().T@np.diag(hx[1:])@u; Hp=up@np.diag(hy[1:])@up.conj().T; C=np.diag([np.sqrt(1-S)]+[1.]*(N-2)); Z=np.trace(H@C@Hp@C).real; Z0=np.trace(H@Hp).real
        X=(hx[1:]*abs(u[:,0])**2).sum(); Xp=(hy[1:]*abs(up[0])**2).sum()
        err=max(err,abs(T-(np.cos(a)*np.cos(b)*(1-k*S)+np.sqrt(k)*S*(np.cos(a)*np.sin(b)*Xp+np.sin(a)*np.cos(b)*X)+np.sin(a)*np.sin(b)*Z))); gap=max(gap,abs(Z-Z0)-2*S)
print('identity error',err,' max of |Z-Z0|-2S (must be <=0):',gap)
# E6*: normalised second moment, nearest point by local search over a fixed list of short vectors around Babai rounding
C6=np.array([[2,-1,0,0,0,0],[-1,2,-1,0,0,0],[0,-1,2,-1,0,-1],[0,0,-1,2,-1,0],[0,0,0,-1,2,0],[0,0,-1,0,0,2]],float); G=np.linalg.inv(C6); B=np.linalg.cholesky(G)   # rows of B: basis of E6*
import itertools
V=np.array([c for c in itertools.product(range(-2,3),repeat=6)],float); L2=((V@B)**2).sum(1); V=V[(L2>0)&(L2<4.01)]; Vb=V@B; print('short vectors used',len(V),'minimal norm',L2[L2>0].min(),'kissing',int((abs(L2-L2[L2>0].min())<1e-9).sum()))
m=[]; 
for _ in range(40):
    r=rng.uniform(size=(20000,6)); r=(r-np.round(r))@B
    for _ in range(30):
        d=(Vb**2).sum(1)[None]-2*r@Vb.T; j=d.argmin(1); imp=d[np.arange(len(r)),j]<-1e-12
        if not imp.any(): break
        r[imp]-=Vb[j[imp]]
    m.append((r**2).sum(1).mean())
m=np.array(m); vol=abs(np.linalg.det(B)); Gm=m.mean()/(6*vol**(1/3)); se=m.std()/np.sqrt(len(m))/(6*vol**(1/3)); ball=6**(1/3)/(8*np.pi)
print(f'G(E6*)={Gm:.6f}+-{se:.6f}; ball bound {ball:.6f}; c_4 <= (ratio)^3 = {(Gm/ball)**3:.4f}; bits {3*np.log2(Gm/ball):.4f}')
