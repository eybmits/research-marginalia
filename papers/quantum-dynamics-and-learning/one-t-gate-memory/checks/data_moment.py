"""Fig. 3(a): M(L) = d(d+1)/2 * E_{x,y} |<psi_x|psi_y>|^4 for two independent random series (1 = independent random states).
2048 x 2048 independent pairs; the coincidences x=y are taken out of the sample and added with their exact weight 2^-L.
usage: data_moment.py n kind draws"""
import sys, json, numpy as np
from circuits import Lab
n, kind, draws = int(sys.argv[1]), sys.argv[2], int(sys.argv[3]); L = Lab(n, 300+n+{'clifford': 0, 'T': 100, 'haar': 200}[kind]); d = L.d; N = 2048; steps = 36; rows = []; eff = []
for _ in range(draws):
    U, ne = L.unitary(kind); eff.append(ne); Ut = U.T.astype(np.complex64); Kd = L.Kdiag.astype(np.float32); P = np.zeros((2*N, d), np.complex64); P[:, 0] = 1; h = np.zeros(2*N, np.int64); row = []
    for t in range(1, steps+1):
        b = L.np.integers(0, 2, 2*N); h = 2*h+b; P = P@Ut; P[b == 1] *= Kd
        G = P[:N].conj()@P[N:].T; g = (G.real**2+G.imag**2)**2; same = h[:N, None] == h[None, N:]
        off = float(g[~same].mean(dtype=np.float64)) if not same.all() else 0.; row.append((2.**-t+(1-2.**-t)*off)*d*(d+1)/2)
    rows.append(row); print(n, kind, ne, 'T=5,10,15,20,25,30,36:', np.round([row[i-1] for i in (5, 10, 15, 20, 25, 30, 36)], 2), flush=True)
json.dump(dict(rows=rows, n_eff=eff), open(f'records/moment_{n}_{kind}.json', 'w'))
