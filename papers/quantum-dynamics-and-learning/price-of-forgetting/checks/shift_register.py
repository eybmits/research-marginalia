"""Closed form of the delay line (paper: Remark 15), in which the last outcome is rewritten as the sign of the new
memory qubit instead of resetting the measured qubit.
n = L+1 qubits on a ring, letters a in {Z,X,Y}.  One step with letter a:
  write: V_a on position 0 (the qubit measured last step, |o>, becomes the a-eigenstate with sign o)
  shift: position j -> j+1 (mod n)
  read : V_a^dagger on position 0, then measure Z there  (reads, in basis a, the qubit written L steps ago)
Checks: (1) uniform forgetting time, sign-free  (2) exact number of causal states = 2*6^L
        (3) a classical model with 2 bits per stored qubit (+1 bit) reproduces every output distribution exactly, for
            the maximally mixed initial state (uniform hidden values and pending sign) and for |0...0>."""
import numpy as np, math, itertools, sys
H1=np.array([[1,1],[1,-1]])/math.sqrt(2); S1=np.diag([1,1j]); I2=np.eye(2)
V=[np.eye(2,dtype=complex), H1.astype(complex), S1@H1]
def embed(g,q,n):
    M=np.array([[1]])
    for i in range(n): M=np.kron(M,g if i==q else I2)
    return M
def shift(n):
    d=2**n; U=np.zeros((d,d))
    for x in range(d):
        bits=[(x>>(n-1-i))&1 for i in range(n)]; nb=[bits[-1]]+bits[:-1]
        U[sum(b<<(n-1-i) for i,b in enumerate(nb)),x]=1
    return U
def cliffords(L):
    n=L+1; Sh=shift(n); return [embed(v.conj().T,0,n)@Sh@embed(v,0,n) for v in V]
# ---------- (2) exact causal states (dense) ----------
def canon(Vv):
    nz=np.abs(Vv)>1e-9; first=nz.argmax(1); W=Vv/Vv[np.arange(len(Vv)),first][:,None]
    code=((np.rint(W.real).astype(np.int8)+1)+3*(np.rint(W.imag).astype(np.int8)+1)).astype(np.uint8)
    return W,[r.tobytes() for r in code]
def causal(n,Cs):
    d=2**n; masks=[((np.arange(d)>>(n-1))==o) for o in (0,1)]
    v0=np.zeros((1,d),complex); v0[0,0]=1; W0,k0=canon(v0); index={k0[0]:0}; states=[W0[0]]; frontier=W0
    while len(frontier):
        new=[]
        for C in Cs:
            W=frontier@C.T
            for mk in masks:
                N=W*mk; N=N[np.abs(N).sum(1)>1e-9]
                if not len(N): continue
                Wc,ks=canon(N)
                for r,k in zip(Wc,ks):
                    if k not in index: index[k]=len(states); states.append(r); new.append(r)
        frontier=np.array(new) if new else np.zeros((0,d),complex)
    S=np.array(states); N=len(S); m=len(Cs); succ=-np.ones((N,m*2),np.int64)
    for a,C in enumerate(Cs):
        W=S@C.T
        for o,mk in enumerate(masks):
            Nn=W*mk; alive=np.abs(Nn).sum(1)>1e-9
            if alive.any():
                _,ks=canon(Nn[alive]); succ[np.where(alive)[0],a*2+o]=[index[k] for k in ks]
    _,lab=np.unique(succ>=0,axis=0,return_inverse=True); lab=lab.ravel(); nc=lab.max()+1
    while True:
        sl=np.where(succ>=0,lab[np.maximum(succ,0)],-1)
        _,l2=np.unique(np.concatenate([lab[:,None],sl],axis=1),axis=0,return_inverse=True); l2=l2.ravel()
        if l2.max()+1==nc: break
        lab=l2; nc=l2.max()+1
    return N,nc
# ---------- (1) uniform forgetting time, sign-free ----------
def forget_time(L):
    n=L+1
    def img_of(a):
        out=[]
        for i in range(2*n):
            z=[(i==q) for q in range(n)]; x=[(i==n+q) for q in range(n)]
            def v(a,z,x):                       # sign-free action of V_a on qubit 0 (H swaps x,z; S: z^=x)
                if a>=1: z[0],x[0]=x[0],z[0]
                if a==2: z[0]^=x[0]
            def vd(a,z,x):
                if a==2: z[0]^=x[0]
                if a>=1: z[0],x[0]=x[0],z[0]
            v(a,z,x); z=[z[-1]]+z[:-1]; x=[x[-1]]+x[:-1]; vd(a,z,x)
            out.append(sum(int(b)<<q for q,b in enumerate(z))|sum(int(b)<<(n+q) for q,b in enumerate(x)))
        return out
    imgs=[img_of(a) for a in range(3)]
    def sp(a,b):
        M=(1<<n)-1; return (((a>>n)&b&M)^((a&M)&(b>>n))).bit_count()&1
    def rref(vs):
        basis={}
        for g in vs:
            for h in sorted(basis,reverse=True):
                if (g>>h)&1: g^=basis[h]
            if g:
                h=g.bit_length()-1
                for k in basis:
                    if (basis[k]>>h)&1: basis[k]^=g
                basis[h]=g
        return tuple(sorted(basis.values()))
    def step(S,img):
        S=[sum(img[i] for i in range(2*n) if (g>>i)&1 and False) or __import__('functools').reduce(lambda r,i:r^img[i],[i for i in range(2*n) if (g>>i)&1],0) for g in S]
        if any(sp(1,g) for g in S):
            anti=[i for i,g in enumerate(S) if sp(1,g)]; g0=S[anti[0]]
            for i in anti[1:]: S[i]^=g0
            S[anti[0]]=1
        else: S=list(rref(S+[1]))
        return rref(S)
    level={()}; t=0                                # start: maximally mixed (empty group)
    while any(len(S)<n for S in level):
        level={step(list(S),img) for S in level for img in imgs}; t+=1
        if t>4*n: return None,None
    pure=set(level); stack=list(pure)
    while stack:
        S=stack.pop()
        for img in imgs:
            T=step(list(S),img)
            if T not in pure: pure.add(T); stack.append(T)
    return t,len(pure)
# ---------- (3) classical 2-bit-per-qubit model ----------
EVEN=[(0,0,0),(0,1,1),(1,0,1),(1,1,0)]
def classical_dist(L,word,mixed):
    """exact output distribution; ontic state = (tuple of L triples, oldest first ... newest last, pending sign o)"""
    dist={}
    def start():
        d={}; vals=EVEN if mixed else [t for t in EVEN if t[0]==0]
        for combo in itertools.product(vals,repeat=L):
            for o in ((0,1) if mixed else (0,)): d[(combo,o)]=d.get((combo,o),0)+len(vals)**-L/(2 if mixed else 1)
        return d
    states=start(); outs={(): states}
    for a in word:
        new={}
        for rec,sts in outs.items():
            for (stored,o),p in sts.items():
                for fresh in [t for t in EVEN if t[a]==o]:          # write pending sign o in basis a
                    st=stored+(fresh,); out=st[0][a]; rest=st[1:]   # read the oldest in basis a
                    new.setdefault(rec+(out,),{}); key=(rest,out)
                    new[rec+(out,)][key]=new[rec+(out,)].get(key,0)+p*0.5
        outs=new
    return {rec:sum(s.values()) for rec,s in outs.items()}
def quantum_dist(L,word,Cs,mixed):
    """record distribution from |0...0> or, as the uniform mixture of all basis states, the maximally mixed state"""
    n=L+1
    if not mixed: return quantum_dist_from(L,word,Cs,0)
    tot={}
    for x in range(2**n):
        for rec,p in quantum_dist_from(L,word,Cs,x).items(): tot[rec]=tot.get(rec,0)+p/2**n
    return tot
def quantum_dist_from(L,word,Cs,x0):
    n=L+1; d=2**n; masks=[((np.arange(d)>>(n-1))==o) for o in (0,1)]
    psi=np.zeros(d,complex); psi[x0]=1; branches={():psi}
    for a in word:
        new={}
        for rec,v in branches.items():
            w=Cs[a]@v
            for o,mk in enumerate(masks):
                x=w*mk
                if np.abs(x).sum()>1e-9: new[rec+(o,)]=x
        branches=new
    return {rec:float(np.vdot(v,v).real) for rec,v in branches.items()}
print(f"{'L':>2} {'qubits':>6} {'forget time':>11} {'sign-free pure states':>21} {'causal states':>13} {'2*6^L':>6} {'bits':>6} {'window bound n+T*log2(3)':>25} | classical 2L+1-bit model: max |P_q - P_c|")
for L in (1,2,3,4):
    n=L+1; Cs=cliffords(L); T,Np=forget_time(L); N,nc=causal(n,Cs)
    worst=0.0; wl=2*L+3 if L<=2 else (2*L+1 if L==3 else 0)
    if wl:
        for word in itertools.product(range(3),repeat=wl):
            for mixed in (True,False):
                q=quantum_dist(L,word,Cs,mixed); c=classical_dist(L,word,mixed)
                keys=set(q)|set(c); worst=max(worst,max(abs(q.get(k,0)-c.get(k,0)) for k in keys))
    chk=f"{worst:.1e} over all {3**wl} words of length {wl}, both starts" if wl else "not run"
    print(f"{L:>2} {n:>6} {T:>11} {Np:>21} {nc:>13} {2*6**L:>6} {math.log2(nc):>6.2f} {n+T*math.log2(3):>25.2f} | {chk}",flush=True)
