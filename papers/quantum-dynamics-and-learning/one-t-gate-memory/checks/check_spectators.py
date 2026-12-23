"""Theorem 2 (number of spectators j = n-n') and the frequencies of the unitary (PU), symplectic (Sp) and orthogonal (SO) types
with j = 0, for uniformly random Clifford circuits.  usage: check_spectators.py n draws seed"""
import sys, random
from collections import Counter
from f2 import *
n,draws,seed=map(int,sys.argv[1:4]); rng=random.Random(77*n+seed); S=Sp(n,rng); z=1<<n; k=1<<(2*n-1)
cod=Counter(); typ=Counter(); fm=iso=0; nprime=Counter()
for t in range(draws):
    M=S.random_matrix(); W=cyclic(S,M,z); r=2*n-W.dim(); cod[r]+=1; B=W.vecs()
    if all(not S.w(k,v) for v in B): fm+=1
    # radical of W
    rows=[sum(S.w(a,b)<<j for j,b in enumerate(B)) for a in B]; R=Span(); rk=sum(R.add(x) for x in rows)
    if rk==0: iso+=1
    nprime[n-rk//2]+=1
    if r==0:
        q=invariant_forms(S,M,z); typ['PU' if not q else 'Sp' if q==[1] else 'SO' if q==[0] else 'odd']+=1
tot=draws; f=lambda c: ' '.join(f"{a}:{c[a]/tot:.4f}" for a in sorted(c)[:9])
print(f"n={n} draws={draws}: P(z cyclic)={cod[0]/tot:.4f} (exact {0.5/(1-4.0**-n):.4f}) | among all: "+' '.join(f"{a} {typ[a]/tot:.4f}" for a in ('PU','Sp','SO'))+f" | cheap case (a) {fm}, cheap case (b) {iso}\n   codim W_z: {f(cod)}\n   n-n': {f(nprime)}")
