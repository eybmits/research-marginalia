"""Checks of the sector lemma behind the memory theorem.   usage: check_sectors.py n draws seed
For random C: W = span of the orbit O of z, R = rad W, rho = dim R, n' , E = 2^(n-n'-rho), D = 2^n'.
(1) B = closure of O under b+c for anticommuting b,c.  Its size must be dim of the Lie algebra predicted by independent sectors:
    SU: 2^rho (D^2-1), SU with paired sectors: 2^(rho-1)(D^2-1), SO: 2^rho D(D-1)/2, USp: 2^rho D(D+1)/2.
(2) How often does the initial stabilizer group S0 = span(z_1..z_n) meet W^perp?  Claimed O(n^2 2^-n)."""
import sys, random
from collections import Counter
from f2 import Sp, Span, cyclic
n, draws, seed = map(int, sys.argv[1:4]); S = Sp(n, random.Random(seed)); z = 1 << n; full = n <= 5
def rank(rows):
    R = Span(); return sum(R.add(v) for v in rows)
size = Counter(); meet = 0; bad = 0; case_b = 0
for _ in range(draws):
    M = S.random_matrix(); B = cyclic(S, M, z).vecs(); w = len(B)
    G = [sum(S.w(a, b) << j for j, b in enumerate(B)) for a in B]; r2 = rank(G); np_ = r2//2; rho = w-r2; e = n-np_-rho; D = 2**np_
    # S0 meets W^perp iff the pairing S0 x W has rank < n
    rk = rank([sum(S.w(1 << (n+i), b) << j for j, b in enumerate(B)) for i in range(n)]); gen = rk == n; meet += not gen
    if full and np_ >= 3:
        O = []; v = z
        while True:
            O.append(v); v = S.ap(M, v)
            if v == z: break
        Bs = set(O); todo = list(O)
        while todo:
            b = todo.pop()
            for a in O:
                if S.w(a, b) and (a ^ b) not in Bs: Bs.add(a ^ b); todo.append(a ^ b)
        k = len(Bs); pred = {2**rho*(D*D-1): 'SU', 2**rho*D*(D-1)//2: 'SO', 2**rho*D*(D+1)//2: 'USp'}
        if rho: pred[2**(rho-1)*(D*D-1)] = 'SU paired'
        size[(np_, rho, e, pred.get(k, 'other'))] += 1
print(f"n={n} draws={draws}: S0 meets W^perp: {meet/draws:.4f}   bound sum {(2**n-1)*sum((r/2+1) for r in range(2*n+1))/(2**(2*n-1)-2):.3f}")
for k, v in sorted(size.items(), reverse=True): print("   n'=%d rho=%d e=%d %-10s %d" % (*k, v))
