"""Random stabilizer reservoirs that never forget uniformly (paper: Proposition 11).
Reservoir: n qubits, binary input a -> fixed Clifford C_a, then Z measured on the first m qubits (u = n-m unmeasured).
Sign-free state = isotropic subspace G of F_2^{2n}; a word is SYNCHRONIZING if it takes the maximally mixed state to a pure one.
T* = 1 + length of the longest non-synchronizing word (the paper's convention); T* = inf if arbitrarily long ones exist.
The paper quotes the fraction of reservoirs with T* = inf. Usage: python3 uniform_esp_search.py n m samples [seed]"""
import random, sys, math, collections, json
random.seed(int(sys.argv[4]) if len(sys.argv)>4 else 1)
n=int(sys.argv[1]); m=int(sys.argv[2]); NS=int(sys.argv[3]); u=n-m
def rand_gates(L):
    gs=[]
    for _ in range(L):
        r=random.random()
        if r<0.3: gs.append(('H',random.randrange(n)))
        elif r<0.5: gs.append(('S',random.randrange(n)))
        else:
            c,t=random.sample(range(n),2); gs.append(('CX',c,t))
    return gs
def images(gs):
    img=[]
    for i in range(2*n):
        g=1<<i
        for gate in gs:
            if gate[0]=='H':
                q=gate[1]; z=(g>>q)&1; x=(g>>(n+q))&1
                if z!=x: g^=(1<<q)|(1<<(n+q))
            elif gate[0]=='S':
                q=gate[1]
                if (g>>(n+q))&1: g^=1<<q
            else:
                c,t=gate[1],gate[2]
                if (g>>(n+c))&1: g^=1<<(n+t)
                if (g>>t)&1: g^=1<<c
        img.append(g)
    return img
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
def apply(img,g):
    r=0; i=0
    while g:
        if g&1: r^=img[i]
        g>>=1; i+=1
    return r
MEAS=[1<<q for q in range(m)]; G0=rref(MEAS)
def step(S,img):
    S=[apply(img,g) for g in S]
    for P in MEAS:
        anti=[i for i,g in enumerate(S) if sp(P,g)]
        if anti:
            g0=S[anti[0]]
            for i in anti[1:]: S[i]^=g0
            S[anti[0]]=P
        else: S=list(rref(S+[P]))
    return rref(S)
def analyse(imgs):
    """returns (Tstar or None if infinite, number of pure sign-free states)"""
    if len(G0)==n: return 1,None
    succ={}; stack=[G0]; pure=set()
    while stack:
        S=stack.pop()
        if S in succ: continue
        row=[]
        for img in imgs:
            T=step(S,img)
            if len(T)==n: pure.add(T)
            else: row.append(T); stack.append(T)
        succ[S]=row
    # longest path among non-pure states (inf if a cycle exists)
    memo={}; onstack=set()
    sys.setrecursionlimit(100000)
    def depth(S):
        if S in memo: return memo[S]
        if S in onstack: raise OverflowError
        onstack.add(S); d=1+max([depth(T) for T in succ[S]],default=0); onstack.discard(S); memo[S]=d; return d
    try: L=depth(G0)
    except OverflowError: return None,None
    # closure of pure states
    stack=list(pure)
    while stack:
        S=stack.pop()
        for img in imgs:
            T=step(S,img)
            if T not in pure: pure.add(T); stack.append(T)
    return L,len(pure)
hist=collections.Counter(); best={}; ninf=0
for it in range(NS):
    L=random.choice([3,4,5,6,8,10,14,20,40])
    gs=[rand_gates(L) for _ in range(2)]
    T,N=analyse([images(g) for g in gs])
    if T is None: ninf+=1; continue
    hist[T]+=1
    if T not in best or (N or 0)>best[T][0]: best[T]=(N or 0,gs)
print(f"n={n} m={m} u={u}: {NS} random reservoirs, {ninf} with T*=inf, {NS-ninf} with finite T*")
print(f"{'T*':>3} {'count':>7} {'max #pure sign-free states':>27} {'log2':>6}  {'window bound 2^T*':>17}")
for T in sorted(hist):
    N=best[T][0]
    print(f"{T:>3} {hist[T]:>7} {N:>27} {math.log2(N) if N else 0:>6.2f}  {2**T:>17}")
