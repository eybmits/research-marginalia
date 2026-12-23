"""Linear algebra over F2 for the circuit U = T C with kick K.  C is a uniformly random Clifford unitary with symplectic matrix M;
z and k are the Pauli vectors of Z on the T-gate qubit and of K.
Pauli vectors are Python integers: bits 0..n-1 are the X part, bits n..2n-1 the Z part."""
import random
class Sp:
    def __init__(s,n,rng): s.n=n; s.N=2*n; s.rng=rng; s.lo=(1<<n)-1
    def w(s,a,b): return (((a&s.lo)&(b>>s.n)).bit_count()+((b&s.lo)&(a>>s.n)).bit_count())&1
    def random_matrix(s):
        """uniform element of Sp(2n,2): images of the hyperbolic basis e_i=X_i, f_i=Z_i by symplectic Gram-Schmidt"""
        pairs=[]; 
        def reduce(v):
            for e,f in pairs:
                a,b=s.w(v,f),s.w(v,e)
                if a: v^=e
                if b: v^=f
            return v
        while len(pairs)<s.n:
            e=reduce(s.rng.getrandbits(s.N))
            if not e: continue
            while True:
                f=reduce(s.rng.getrandbits(s.N))
                if s.w(e,f): break
            pairs.append((e,f))
        return [p[0] for p in pairs]+[p[1] for p in pairs]      # columns: image of basis vector i
    def ap(s,M,v):
        r=0; i=0
        while v:
            if v&1: r^=M[i]
            v>>=1; i+=1
        return r
    def inv(s,M):
        """M^-1 from the symplectic form: coordinate of v along e_i is w(v,f_i), along f_i is w(v,e_i)"""
        n=s.n; out=[0]*s.N
        for j in range(s.N):
            v=1<<j; r=0
            for i in range(n):
                if s.w(v,M[n+i]): r|=1<<i
                if s.w(v,M[i]): r|=1<<(n+i)
            out[j]=r
        return out
class Span:
    def __init__(s): s.b={}
    def red(s,v):
        while v:
            h=v.bit_length()
            if h not in s.b: return v
            v^=s.b[h]
        return 0
    def add(s,v):
        v=s.red(v)
        if v: s.b[v.bit_length()]=v; return True
        return False
    def dim(s): return len(s.b)
    def vecs(s): return list(s.b.values())
def cyclic(S,M,v):
    W=Span()
    while W.add(v): v=S.ap(M,v)
    return W
def s_gate_derivable(S,M,Mi,z,k):
    """closure of the Pauli set A of G (T gate).  Returns (S_z in G by the elementary words?, dim A)"""
    A=Span(); A.add(k); have_z=False
    while True:
        new=[]
        B=A.vecs(); MB=[S.ap(M,a) for a in B]
        def even(vs):
            odd=[v for v in vs if S.w(z,v)]; ev=[v for v in vs if not S.w(z,v)]
            return ev+[odd[0]^v for v in odd[1:]], (odd[0] if odd else None)
        ev,oa=even(B); evM,ob=even(MB)
        new+= [S.ap(Mi,a) for a in ev]+evM
        if oa is not None and ob is not None:
            new.append(z)
            # odd element of A cap MA ?  A cap MA contains an odd vector iff  ob in A + (even part of MA)
            C=Span(); [C.add(v) for v in B]; [C.add(v) for v in evM]
            if A.red(ob)==0 : return True,A.dim()
            # evM subset of A after closure, so testing ob in A is enough at the fixed point
        grew=False
        for v in new: grew|=A.add(v)
        if not grew: return False,A.dim()
def invariant_forms(S,M,z):
    """quadratic forms q with q(a+b)=q(a)+q(b)+w(a,b), q(Mv)=q(v), q(z)=1.  q is fixed by its values on the basis.
    returns list of Arf invariants (0: orthogonal type J symmetric, 1: symplectic type) -- at most a few"""
    N=S.N;n=S.n
    def base(v): return ((v&S.lo)&(v>>n)).bit_count()&1      # q0 with q0(basis)=0
    # q = q0 + <l,.>, unknown l (N bits): q0(M e_i)+<l,M e_i> = q0(e_i)+<l,e_i>;  <l,z>=1+q0(z)
    rows=[]
    for i in range(N): rows.append((M[i]^(1<<i), base(M[i])^base(1<<i)))
    rows.append((z,1^base(z)))
    piv={}
    for r,c in rows:
        while r:
            h=r.bit_length()
            if h in piv: r^=piv[h][0]; c^=piv[h][1]
            else: piv[h]=(r,c); break
        else:
            if c: return []
    free=[j for j in range(1,N+1) if j not in piv]
    sols=[]
    if len(free)>6: return ['many']
    for m in range(1<<len(free)):
        l=0
        for t,j in enumerate(free):
            if m>>t&1: l|=1<<(j-1)
        for h in sorted(piv):
            r,c=piv[h]
            if ((r&l).bit_count()&1)!=c: l^=1<<(h-1)
        arf=0
        for i in range(n): arf^= (l>>i&1)&(l>>(n+i)&1)
        sols.append(arf)
    return sols
def orbits(S,M,z):
    """number of orbits of <M,t_z> on F_2^{2n} (small n)"""
    seen=bytearray(1<<S.N); c=0
    for v in range(1<<S.N):
        if seen[v]: continue
        c+=1; st=[v]; seen[v]=1
        while st:
            a=st.pop()
            for b in (S.ap(M,a), a^z if S.w(a,z) else a):
                if not seen[b]: seen[b]=1; st.append(b)
    return c
