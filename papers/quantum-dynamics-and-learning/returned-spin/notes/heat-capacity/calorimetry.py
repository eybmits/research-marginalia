# Claim: port and bath at one temperature, [U,H_P+H_B]=0. One port gets an energy signal. c_s = fraction still inside after s steps, from port energies only.
# sum_{s=1}^S c_s = [Var H_B - <h_B(S) h_B>]/Var H_P  -> C_B/C_P if the bath forgets; <= 2 C_B/C_P always.
import numpy as np,scipy.linalg as sl
r=np.random.default_rng(3)
def haar(d):
    q,t=np.linalg.qr(r.normal(size=(d,d))+1j*r.normal(size=(d,d)));return q*(np.diag(t)/abs(np.diag(t)))
def th(e,b):p=np.exp(-b*(e-e.min()));return p/p.sum()
def var(e,p):return p@e**2-(p@e)**2
def inside(U,eP,pP,x,S,rho_in):           # x: bath operator response; returns c_s from port output energies
    d,D=len(eP),len(x);out=[];M=np.kron(rho_in,x)
    for s in range(S):
        R=(U@M@U.conj().T).reshape(d,D,d,D);out.append((eP@np.einsum('aibi->ab',R).diagonal()).real)
        y=np.einsum('aiaj->ij',R);M=np.kron(np.diag(pP),y)
    return np.array(out)
print('A. exact conservation, random blocks, random bath eigenbasis, bath levels = random integers (port gap 1)')
for D in(4,8,16,32):
  for b in(0.,.7,2.):
    eB=np.sort(r.integers(0,max(3,int(np.log2(D))+1),D)).astype(float);eP=np.array([0.,1.]);W=np.kron(np.eye(2),haar(D))
    E=(eP[:,None]+eB).ravel();U=np.zeros((2*D,2*D),complex)
    for v in np.unique(E):i=np.where(E==v)[0];U[np.ix_(i,i)]=haar(len(i))
    U=W@U@W.conj().T;V=W[:D,:D];pB=th(eB,b);pP=th(eP,b);tB=V@np.diag(pB)@V.conj().T
    psi=np.array([.6,.8*np.exp(.4j)]);dr=np.outer(psi,psi.conj())-np.diag(pP)          # arbitrary strong coherent input
    dE=eP@dr.diagonal().real;g=inside(U,eP,pP,tB,3000,dr)/dE;c=1-np.cumsum(g);C=var(eB,pB)/var(eP,pP)
    print(f' D={D:3d} beta={b}: sum c = {c.sum():.4f}   C_B/C_P = {C:.4f}   max partial sum/(C_B/C_P)={np.cumsum(c).max()/C:.3f}',flush=True)
print('B. real coupling: H = w/2 Z_P + H_B(chaotic Ising chain) + lam X_P X_1, contact time t; conservation only approximate')
X=np.array([[0,1],[1,0.]]);Z=np.diag([1.,-1])
def op(A,i,n):return np.kron(np.kron(np.eye(2**i),A),np.eye(2**(n-i-1)))
for m in(4,6):
    HB=sum(op(Z,i,m)@op(Z,i+1,m) for i in range(m-1))+sum(1.05*op(X,i,m)+.5*op(Z,i,m) for i in range(m));eB,Q=np.linalg.eigh(HB);D=2**m;w=2.;eP=np.array([w/2,-w/2])
    for b in(0.,.3):
      for lam,t in((.4,2.),(.2,5.),(.1,10.),(.05,20.)):
        H=np.kron(np.diag(eP),np.eye(D))+np.kron(np.eye(2),HB)+lam*np.kron(X,op(X,0,m));U=sl.expm(-1j*t*H);pP=th(eP,b);pB=th(eB,b)
        T=np.einsum('ab,cd->acbd',np.eye(2),np.eye(2));S=1500 if m==6 else 6000
        x=Q@np.diag(pB)@Q.T+0j
        for _ in range(S):x=np.einsum('aiaj->ij',(U@np.kron(np.diag(pP),x)@U.conj().T).reshape(2,D,2,D))
        dr=np.diag([1.,0])-np.diag(pP);g=inside(U,eP,pP,x,S,dr)/(eP@dr.diagonal());c=1-np.cumsum(g);C=var(eB,pB)/var(eP,pP)
        eb=(x@HB).trace().real;tot=g.sum();mean=(np.arange(S)*g).sum()/tot
        print(f' m={m} beta={b} lam={lam} t={t}: energy returned={tot:.3f}  mean residence/(C_B/C_P)={mean/C:.3f}  C_B/C_P={C:.1f}  bath energy {eb:.2f} vs thermal {pB@eB:.2f}',flush=True)
