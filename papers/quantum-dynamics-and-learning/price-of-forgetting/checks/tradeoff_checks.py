"""Annealed scrambling model (paper: Proposition 12): probability that ONE step of a fresh uniformly random Clifford
unitary followed by the measurement of m qubits purifies a memory of u qubits that still has k logical qubits.
Proved bound: p <= 3.8 * 2^-u."""
import random, math, time, sys, collections
random.seed(3)
def mk(n,m):
    M=(1<<n)-1
    def sp(a,b): return (((a>>n)&b&M)^((a&M)&(b>>n))).bit_count()&1
    return sp
def rank(vs):
    basis={}
    for g in vs:
        while g:
            h=g.bit_length(); p=basis.get(h)
            if p is None: basis[h]=g; break
            g^=p
    return len(basis)
print("(A) one-step purification probability, fresh uniformly random Clifford (annealed model)")
print(f"{'u':>2} {'m':>2} {'k':>2} {'trials':>8} {'p':>10} {'p*2^u':>7}   proved bound on p*2^u: 3.8")
for u,m,k in [(2,1,1),(3,1,1),(4,1,1),(5,1,1),(6,1,1),(7,1,1),(2,2,1),(3,3,1),(4,4,1),(5,5,1),(6,6,1),(3,3,2),(4,4,2),(3,3,3)]:
    n=u+m; sp=mk(n,m); r=n-k; trials=min(400000,max(20000,300*2**(k*u))); hits=0
    zmask=(1<<m)-1; xmask=zmask<<n
    for _ in range(trials):
        G=[1<<q for q in range(r)]                       # Z_0..Z_{r-1}, then a random Clifford
        for _ in range(6*n):
            t=random.randrange(1,1<<(2*n)); G=[g^t if sp(g,t) else g for g in G]
        piv={}; K=[]
        for g in G:
            while True:
                x=g&xmask
                if not x: K.append(g); break
                b=x&-x; p=piv.get(b)
                if p is None: piv[b]=g; break
                g^=p
        if rank([g&~zmask for g in K])==u: hits+=1
    print(f"{u:>2} {m:>2} {k:>2} {trials:>8} {hits/trials:>10.2e} {hits/trials*2**u:>7.2f}",flush=True)

