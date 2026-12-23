"""Fig. 2(b): number of spectator qubits j = n - n' for uniformly random Clifford circuits.   usage: data_spectators.py n draws seed"""
import sys, random, json
from f2 import Sp, Span, cyclic
from collections import Counter
n, N, seed = map(int, sys.argv[1:4]); S = Sp(n, random.Random(seed)); z = 1 << n; c = Counter()
for _ in range(N):
    M = S.random_matrix(); B = cyclic(S, M, z).vecs(); R = Span(); r = 0
    for a in B:
        v = 0
        for j, b in enumerate(B): v |= S.w(a, b) << j
        r += R.add(v)
    c[n-r//2] += 1
json.dump(dict(n=n, draws=N, counts={str(k): v for k, v in sorted(c.items())}), open(f'records/spectators_{n}_{seed}.json', 'w')); print(n, N, sorted(c.items()))
