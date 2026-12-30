# Finite-stream theorem as stated in the Letter, on fully general devices: time dependent, biased, non-unital, quantum contacts,
# memory cut (random measure-and-prepare) after runs of random length <= k.   Claim: 2A - 2R + X >= sum_blocks Q_b/(n_b+1)  (n_b = block length)
import sys,numpy as np
P=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]],complex);I2=np.eye(2)/2
def iso(r,a,b,eps):                                                   # random isometry b->a, eps small: close to the trivial one
    M=np.eye(a,b)*(1/eps if eps else 0)+r.normal(size=(a,b))+1j*r.normal(size=(a,b));q,R=np.linalg.qr(M);return q*(np.diag(R)/abs(np.diag(R)))
def device(r,D,L,k,eps):
    E=int(r.integers(1,4));cuts=[];n=0;steps=[]
    for j in range(L):
        V=iso(r,2*D*E,2*D,eps).reshape(2,D,E,2*D).transpose(2,0,1,3).reshape(E,2*D,2*D);n+=1;c=n==k or r.random()<.3 or j==L-1
        if c:
            u=iso(r,D+int(r.integers(0,3)),D,eps*r.integers(0,2));z=[iso(r,D,1,0)[:,0] if r.random()<.5 else np.eye(D)[q%D] for q in range(len(u))];steps.append((V,(u,z)));cuts.append(n);n=0
        else:steps.append((V,None))
    return steps,cuts
def test(r,D,L,k,eps):
    steps,cuts=device(r,D,L,k,eps);h=iso(r,D,D,0);w=r.random(D);m0=h@np.diag(w/w.sum())@h.conj().T;lhs=rhs=0;Q=[0.]*len(cuts)
    for a in P:
        def go(V,M):return np.einsum('eij,jk,elk->il',V,M,V.conj()).reshape(2,D,2,D)
        tr=lambda T:np.einsum('aibi,ba->',T,a).real;mem=lambda T:np.einsum('aiaj->ij',T);wm=lambda T:np.einsum('aibj,ba->ij',T,a)
        m=m0.copy();X=np.zeros_like(m);Y=np.zeros_like(m);x=X.copy();y=X.copy();b=0;mu=0;same=late=co=0;n=0;inb=0
        for V,cut in steps:
            S,T=go(V,np.kron(a/2,m)),go(V,np.kron(I2,m));TX,TY,Tx,Ty=(go(V,np.kron(I2,q)) for q in(X,Y,x,y))
            same+=tr(S);late+=tr(TX);co+=tr(TY);mu+=tr(T);inb+=2-2*tr(S)-2*tr(Tx)+2*tr(Ty);n+=1
            m,X,Y,x,y=mem(T),mem(TX)+mem(S),mem(TY)+wm(T),mem(Tx)+mem(S),mem(Ty)+wm(T)
            if cut:
                u,z=cut;f=lambda M:sum((u[q]@M@u[q].conj())*np.outer(z[q],z[q].conj()) for q in range(len(u)))
                m,X,Y=f(m),f(X),f(Y);x=0*x;y=0*y;Q[b]+=inb;inb=0;b+=1
        lhs+=2*L-2*same-2*late+2*co-mu**2
    return lhs,sum(q/(n+1) for q,n in zip(Q,cuts)),sum(Q)
seed=int(sys.argv[1]);r=np.random.default_rng(seed);k=int(sys.argv[2]);N=int(sys.argv[3]);worst=9;ratio=9
for _ in range(N):
    l,b,q=test(r,int(r.integers(1,5)),int(r.integers(2,9)),k,r.choice([0,.03,.1,.3,1]));worst=min(worst,l-b);ratio=min(ratio,l/b) if b>1e-6 else ratio
print(f'k<={k}: {N} devices, smallest (left - right) = {worst:.2e}, smallest left/right = {ratio:.4f}  (theorem: >=0 and >=1)')
