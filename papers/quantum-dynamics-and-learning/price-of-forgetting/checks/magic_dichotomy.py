"""Rigidity of stabilizer statistics and the counter reservoir (paper: Lemma 16, Proposition 18, Table I).
Usage: python3 magic_dichotomy.py A   (counter reservoir)   or   python3 magic_dichotomy.py B   (rigidity)
(A) Counter reservoir (Proposition 18): counter C (c qubits, P=2^c), data D, flag Q1, readout Q2 (Q1,Q2 measured each step).
    Step a: R_a on D; C+=1; if C==0: Q1^=1, SWAP(D,Q2). Forgetting time, exact causal states, eps-separated states.
(B) Lemma 16: for stabilizer reservoirs the record laws of two states under any word differ in TV by 0 or >= 1/2.
    Checked on random 3-qubit Clifford reservoirs, against the same reservoirs with one non-Clifford gate."""
import numpy as np, itertools, sys, time
rng=np.random.default_rng(7)
def ry(t): return np.array([[np.cos(t/2),-np.sin(t/2)],[np.sin(t/2),np.cos(t/2)]],complex)
def rx(t): return np.array([[np.cos(t/2),-1j*np.sin(t/2)],[-1j*np.sin(t/2),np.cos(t/2)]],complex)
H1=np.array([[1,1],[1,-1]],complex)/np.sqrt(2); S1=np.diag([1,1j]); T1=np.diag([1,np.exp(1j*np.pi/4)])
GATES={'clifford':[H1,S1@H1],'magic':[ry(1.0),rx(1.0)]}
X,Y,Z=np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1.,-1])
def bloch(U):   # Bloch vector of U^dag Z U (the direction probed when U is applied before a Z measurement)
    O=U.conj().T@Z@U; return np.real([np.trace(O@X)/2,np.trace(O@Y)/2,np.trace(O@Z)/2])
def words(L): return itertools.product(range(2),repeat=L)
def prod(gs,w):
    U=np.eye(2,dtype=complex)
    for a in w: U=gs[a]@U
    return U
# ---------- (A) counter reservoir ----------
def build(c,gs):
    P=2**c; dim=P*8; perm=np.zeros((dim,dim))
    for k,d,q1,q2 in itertools.product(range(P),range(2),range(2),range(2)):
        k2=(k+1)%P; f=int(k2==0); d2,q22=(q2,d) if f else (d,q2)
        perm[k2*8+d2*4+(q1^f)*2+q22, k*8+d*4+q1*2+q2]=1
    K=[]
    for a,R in enumerate(gs):
        U=perm@np.kron(np.eye(P),np.kron(R,np.eye(4)))
        for o in range(4):
            pr=np.array([1.0 if (i&3)==o else 0 for i in range(dim)]); K.append(pr[:,None]*U)
    return P,dim,K
def all_rank1(dim,K,T):
    st=[(np.eye(dim,dtype=complex),0)]
    while st:
        M,t=st.pop()
        if t==T:
            s=np.linalg.svd(M,compute_uv=False)
            if s[1]>1e-8*s[0]: return False
            continue
        for k in K:
            N=k@M
            if np.abs(N).max()>1e-10: st.append((N,t+1))
    return True
def causal(P,gs,eps_list):
    """Causal states = (kappa,q1,q2, projection of D's Bloch vector on the directions probed before the next wrap)."""
    exact=0; packs={e:0 for e in eps_list}
    for kap in range(P):
        probes=np.array([bloch(prod(gs,w)) for w in words(P-kap)])
        D=[]
        for v in words(kap):
            U=prod(gs,v)
            for q in (0,1):
                psi=U[:,q]; rho=np.outer(psi,psi.conj())
                D.append(np.real([np.trace(rho@X),np.trace(rho@Y),np.trace(rho@Z)]))
        D=np.array(D); F=D@probes.T                     # probe values n_w . r
        exact+=4*len({tuple(np.round(f,7)) for f in F})
        for e in eps_list:
            cen=[]
            for f in F:
                if not cen or (0.5*np.abs(np.array(cen)-f).max(axis=1)).min()>e: cen.append(f)
            packs[e]+=4*len(cen)
    return exact,packs
def brute_causal(P,dim,K,H):
    """Exact causal-state count from full simulation: reachable pure states, future laws over all words of length H."""
    seen={}; front=[]
    def key(v):
        i=np.argmax(np.abs(v)); v=v*np.exp(-1j*np.angle(v[i]))/np.linalg.norm(v)
        return tuple(np.round(np.concatenate([v.real,v.imag]),7))
    for w in words(P+1):
        for b in range(dim):
            recs=[np.eye(dim,dtype=complex)[:,b]]
            for a in w:
                recs=[k@x for x in recs for k in K[4*a:4*a+4]]; recs=[x for x in recs if np.linalg.norm(x)>1e-9]
            for x in recs:
                kk=key(x)
                if kk not in seen: seen[kk]=x/np.linalg.norm(x); front.append(kk)
    while front:
        nf=[]
        for kk in front:
            for k in K:
                y=k@seen[kk]
                if np.linalg.norm(y)>1e-9:
                    k2=key(y)
                    if k2 not in seen: seen[k2]=y/np.linalg.norm(y); nf.append(k2)
        front=nf
    Psi=np.array(list(seen.values())).T; sig=[]
    for w in words(H):
        br=[Psi]
        for a in w:
            br=[k@M for M in br for k in K[4*a:4*a+4]]; br=[M for M in br if np.abs(M).max()>1e-10]
        sig.append(np.array([np.sum(np.abs(M)**2,axis=0) for M in br]))
    S=np.concatenate(sig,axis=0)
    return Psi.shape[1],len({tuple(np.round(S[:,j],6)) for j in range(S.shape[1])})
if 'A' in sys.argv[1:]:
    eps=(0.05,0.1,0.2)
    for c in (2,3):
        for nm,gs in GATES.items():
            P,dim,K=build(c,gs); t0=time.time()
            print(f"c={c} n={c+3} P={P} {nm}: all rank<=1 at T=P: {all_rank1(dim,K,P)}, at T=P+1: {all_rank1(dim,K,P+1)}"
                  f"  [{time.time()-t0:.0f}s]",flush=True)
    P,dim,K=build(2,GATES['magic']); print("brute force P=4 magic, horizon 2P: (pure states, causal) =",brute_causal(P,dim,K,8),
          " formula:",causal(4,GATES['magic'],eps)[0],flush=True)
    P,dim,K=build(2,GATES['clifford']); print("brute force P=4 clifford, horizon 2P:",brute_causal(P,dim,K,8),
          " formula:",causal(4,GATES['clifford'],eps)[0],flush=True)
    print(f"{'P':>3} {'n':>2} {'gates':9} {'M exact':>8} {'window 3(P+1)':>13} " + " ".join(f"M_eps={e}" for e in eps))
    for c in (2,3,4):
        for nm,gs in GATES.items():
            P=2**c; ex,pk=causal(P,gs,eps)
            print(f"{P:>3} {c+3:>2} {nm:9} {np.log2(ex):8.2f} {3*(P+1):13d} "+" ".join(f"{np.log2(pk[e]):9.2f}" for e in eps),flush=True)
# ---------- (B) rigidity of stabilizer statistics ----------
def rand_clifford(n,g=30):
    U=np.eye(2**n,dtype=complex); I=np.eye(2)
    def on(q,G): 
        M=np.array([[1]],complex)
        for i in range(n): M=np.kron(M,G if i==q else I)
        return M
    for _ in range(g):
        t=rng.integers(3); q=rng.integers(n)
        if t==0: U=on(q,H1)@U
        elif t==1: U=on(q,S1)@U
        else:
            r=(q+1+rng.integers(n-1))%n; C=np.zeros((2**n,2**n))
            for i in range(2**n):
                j=i^(1<<(n-1-r)) if (i>>(n-1-q))&1 else i; C[j,i]=1
            U=C@U
    return U
def rigidity(n,Us,depth,H,cap=120):
    d=2**n; P0=np.diag([1.0 if (i>>(n-1))&1==0 else 0 for i in range(d)]); Pr=[P0,np.eye(d)-P0]
    K=[[Pr[o]@U for o in (0,1)] for U in Us]
    seen={}; front=[np.eye(d)/d]
    for _ in range(depth):
        nf=[]
        for rho in front:
            for a in range(len(Us)):
                for k in K[a]:
                    s=k@rho@k.conj().T; p=np.real(np.trace(s))
                    if p>1e-9:
                        s=s/p; kk=tuple(np.round(np.concatenate([s.real.ravel(),s.imag.ravel()]),6))
                        if kk not in seen: seen[kk]=s; nf.append(s)
        front=nf
    st=list(seen.values()); st=[st[i] for i in rng.permutation(len(st))[:cap]]
    mins=[]
    for w in words(H):
        Ks=[np.eye(d)]
        for a in w: Ks=[k@M for M in Ks for k in K[a]]
        L=np.array([[np.real(np.trace(k@r@k.conj().T)) for k in Ks] for r in st])
        D=0.5*np.abs(L[:,None,:]-L[None,:,:]).sum(-1); D=D[D>1e-7]
        if D.size: mins.append(D.min())
    return len(seen),min(mins) if mins else None
if 'B' in sys.argv[1:]:
    found=0
    for trial in range(60):
        Us=[rand_clifford(3),rand_clifford(3)]
        nC,mC=rigidity(3,Us,8,4)
        if nC<10: continue          # skip reservoirs whose measured qubit decouples (only 2 states)
        found+=1
        if found>8: break
        Tq=np.kron(np.eye(2),np.kron(T1,np.eye(2)))
        nM,mM=rigidity(3,[Us[0],Tq@Us[1]],6,4)
        f=lambda m: "none" if m is None else f"{m:.4f}"
        print(f"trial {trial}: Clifford: {nC} states, min nonzero TV {f(mC)} | with a T gate: {nM} states, min nonzero TV {f(mM)}",flush=True)
