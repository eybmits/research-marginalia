"""Stabilizer reservoirs as Lagrangian relations (paper: Sec. IV, Sec. VIII and Appendix B).
Sign-free, one step of a stabilizer reservoir with m measured qubits acts on its u memory qubits as a Lagrangian
relation R in W (+) W, W = F_2^{2u}: H -> R(H) = {h' : (h,h') in R for some h in H}. The relations that occur are
exactly the Lagrangian ones with dim K <= m. A reservoir forgets uniformly (T* < inf) iff the graph of sign-free states
reachable from the maximally mixed state has no cycle through mixed states; then T* is the number of mixed states on a
longest path, and N is the number of reachable pure states (Table II).
Usage: python3 relations.py exhaust2   (rows u = 2 of Table II: all two-letter reservoirs, 3x10^6 random three-letter ones)"""
import random, itertools, sys, math, time, collections
def mkform(nq):
    M=(1<<nq)-1
    return lambda a,b: (((a>>nq)&b&M)^((a&M)&(b>>nq))).bit_count()&1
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
class Space:
    def __init__(s,u):
        s.u=u; s.w=2*u; s.full=(1<<s.w)-1
        # relation vectors: bits [0,2u) = h (input copy), [2u,4u) = h' (output copy).  Form on 4u bits = form(h)+form(h').
        s.f=mkform(u)
        def frel(a,b): return s.f(a&s.full,b&s.full)^s.f(a>>s.w,b>>s.w)
        s.frel=frel
    def apply(s,R,H):
        """R: tuple of 2u ints (4u bits), H: rref tuple of ints (2u bits)."""
        piv={}
        for g in H: piv[g.bit_length()-1]=g
        rows=[]
        for r in R:
            h=r&s.full
            for p in sorted(piv,reverse=True):
                if (h>>p)&1: h^=piv[p]
            rows.append((h,r>>s.w))
        out=[]; basis={}
        for h,o in rows:
            while h:
                p=h.bit_length()-1
                if p in basis: bh,bo=basis[p]; h^=bh; o^=bo
                else: basis[p]=(h,o); break
            else: out.append(o)
        return rref(out)
    def rand_relation(s,depth=None):
        """random Lagrangian in F_2^{4u}: random symplectic (transvections) applied to span of the 'Z' vectors.
        Relation-space layout: qubits 0..u-1 = input copy, u..2u-1 = output copy -> need a form on 4u bits in that layout;
        we sample in the standard 2u-qubit layout and convert."""
        n2=2*s.u; f2=mkform(n2); L=[1<<q for q in range(n2)]
        for _ in range(depth or 8*n2):
            t=random.randrange(1,1<<(2*n2)); L=[g^t if f2(g,t) else g for g in L]
        return tuple(s.conv(g) for g in L)
    def conv(s,g):
        """2u-qubit standard layout (z_0..z_{2u-1}, x_0..x_{2u-1}) -> (h | h') with h=(z_0..z_{u-1},x_0..x_{u-1})"""
        u=s.u; n2=2*u
        z=g&((1<<n2)-1); x=g>>n2
        h=(z&((1<<u)-1))|((x&((1<<u)-1))<<u)
        hp=(z>>u)|((x>>u)<<u)
        return h|(hp<<s.w)
def analyse(sp,Rs,cap=200000):
    """returns (Tstar or None, N pure reachable)"""
    u=sp.u; start=(); succ={}; stack=[start]; pure=set(); cache={}
    def ap(i,H):
        key=(i,H)
        if key not in cache: cache[key]=sp.apply(Rs[i],H)
        return cache[key]
    while stack:
        H=stack.pop()
        if H in succ: continue
        row=[]
        for i in range(len(Rs)):
            T=ap(i,H)
            if len(T)==u: pure.add(T)
            else: row.append(T); stack.append(T)
        succ[H]=row
        if len(succ)>cap: return None,None
    memo={}; on=set(); sys.setrecursionlimit(1000000)
    def depth(H):
        if H in memo: return memo[H]
        if H in on: raise OverflowError
        on.add(H); d=1+max([depth(T) for T in succ[H]],default=0); on.discard(H); memo[H]=d; return d
    try: L=depth(start)
    except OverflowError: return None,None
    stack=list(pure)
    while stack:
        H=stack.pop()
        for i in range(len(Rs)):
            T=ap(i,H)
            if T not in pure: pure.add(T); stack.append(T)
    return L,len(pure)
if __name__=="__main__":
    mode=sys.argv[1]
    if mode=="exhaust2":                       # u=2, all 2295 relations, all unordered pairs
        random.seed(0); sp=Space(2)
        # enumerate all Lagrangian relations by BFS under transvections
        n2=4; f2=mkform(n2); start=rref([1<<q for q in range(n2)]); seen={start}; fr=[start]
        while fr:
            nx=[]
            for L in fr:
                for t in range(1,1<<(2*n2)):
                    M=rref([g^t if f2(g,t) else g for g in L])
                    if M not in seen: seen.add(M); nx.append(M)
            fr=nx
        rels=[tuple(sp.conv(g) for g in L) for L in seen]; print("relations:",len(rels),flush=True)
        # precompute action tables on all isotropic subspaces of F_2^4
        iso=set([()]); fr=[()]
        while fr:
            nx=[]
            for H in fr:
                for v in range(1,16):
                    if all(sp.f(v,g)==0 for g in H):
                        G=rref(list(H)+[v])
                        if G not in iso: iso.add(G); nx.append(G)
            fr=nx
        iso=sorted(iso,key=lambda H:(len(H),H)); idx={H:i for i,H in enumerate(iso)}; pureidx=[i for i,H in enumerate(iso) if len(H)==2]
        print("isotropic subspaces:",len(iso),"Lagrangians:",len(pureidx),flush=True)
        tab=[[idx[sp.apply(R,H)] for H in iso] for R in rels]
        ispure=[len(H)==2 for H in iso]; best=collections.defaultdict(int); cnt=collections.Counter(); t0=time.time()
        for k in (2,3):
            if k==3: combos=(tuple(random.sample(range(len(rels)),3)) for _ in range(3000000))
            else: combos=itertools.combinations_with_replacement(range(len(rels)),2)
            bestk=collections.defaultdict(int); fin=0; tot=0
            for c in combos:
                tot+=1; T=[tab[i] for i in c]
                # reachable from 0 (index 0 is the empty subspace)
                reach={0}; st=[0]
                while st:
                    s=st.pop()
                    for t in T:
                        x=t[s]
                        if x not in reach: reach.add(x); st.append(x)
                # definiteness: no cycle among non-pure reachable states
                np_=[s for s in reach if not ispure[s]]
                indeg={s:0 for s in np_}
                for s in np_:
                    for t in T:
                        x=t[s]
                        if not ispure[x]: indeg[x]+=1
                q=[s for s in np_ if indeg[s]==0]; done=0; lev={s:1 for s in np_}
                while q:
                    s=q.pop(); done+=1
                    for t in T:
                        x=t[s]
                        if not ispure[x]:
                            lev[x]=max(lev[x],lev[s]+1); indeg[x]-=1
                            if indeg[x]==0: q.append(x)
                if done<len(np_): continue
                fin+=1; Ts=max(lev.values())   # T* = number of non-pure states on the longest path from the mixed state
                N=sum(1 for s in reach if ispure[s])
                bestk[Ts]=max(bestk[Ts],N)
            print(f"u=2, k={k} letters: {tot} reservoirs ({'all' if k==2 else 'random'}), {fin} forget uniformly; max N by T*: "+
                  ", ".join(f"T*={T}: {N}" for T,N in sorted(bestk.items()))+f"   [{time.time()-t0:.0f}s]",flush=True)
