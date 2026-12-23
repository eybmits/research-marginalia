"""Fig. 3(b): two-sided classical memory cost at mean fidelity F = 1/2 for single circuits, all 2^L series, L <= Lmax.
upper: explicit codebook (function fid); 'upper' = smallest integer m found with F >= 1/2, 'bits' = interpolation.
lower: m >= log2(1/M_k) - k with M_k <= largest eigenvalue of the Gram matrix 2^-L <psi_x|psi_y>^k (Lemma S9); best k <= kmax.
usage: data_two_sided.py n kind index Lmax   (index = which draw of the seeded sequence)"""
import sys, json, numpy as np
from circuits import Lab
n, kind, index, Lm = int(sys.argv[1]), sys.argv[2], int(sys.argv[3]), int(sys.argv[4]); Q = Lab(n, 900+n+{'clifford': 0, 'T': 100, 'haar': 200}[kind]); d = Q.d
def fid(X, m, starts=1, it=8):   # best mean fidelity found with 2^m memory states: k-means for pure states
    best = 0; K = 2**m
    if K >= len(X): return 1.
    for _ in range(starts):
        C = X[Q.np.choice(len(X), K, replace=False)].copy(); old = 0
        for _ in range(it):
            A = abs(X@C.conj().T)**2; a = A.argmax(1); f = float(A[np.arange(len(X)), a].mean())
            if f-old < 1e-4: break
            old = f; order = np.argsort(a, kind='stable'); cuts = np.searchsorted(a[order], np.arange(K+1))
            for w in range(K):
                S = X[order[cuts[w]:cuts[w+1]]]
                if len(S) == 0: C[w] = X[A[np.arange(len(X)), a].argmin()]; continue
                v = C[w]
                for _ in range(4): v = S.T@(S.conj()@v)
                C[w] = v/np.linalg.norm(v)
        best = max(best, f)
    return best
def lower(P, L, kmax=5):
    G = (P.conj()@P.T).astype(np.complex64); A = G.copy(); best = 0; N = len(P)
    for k in range(1, kmax+1):
        if k > 1: A *= G
        v = Q.np.normal(size=N).astype(np.complex64); lam = 0
        for it in range(400):                      # power iteration; the matrix is positive semidefinite
            w = A@v; new = float(np.linalg.norm(w)/np.linalg.norm(v)); v = w/np.linalg.norm(w)
            if abs(new-lam) < 1e-5*new: break
            lam = new
        best = max(best, L-np.log2(new*(1+1e-3))-k)  # 1e-3: margin for the finite iteration
    return best
for _ in range(index+1): U, ne = Q.unitary(kind)
P = np.zeros((1, d), np.complex64); P[0, 0] = 1; U = U.astype(np.complex64); Kd = Q.Kdiag.astype(np.float32); bits, up, lo = [], [], []
for L in range(1, Lm+1):
    P = P@U.T; P = np.concatenate([P, P*Kd]); lo.append(lower(P, L)); f0 = fid(P, 0)
    if f0 >= .5: bits.append(0.); up.append(0); continue
    m = max(0, up[-1]-1) if up else 0; f0 = fid(P, m)
    while f0 >= .5 and m > 0: m -= 1; f0 = fid(P, m)
    while True:
        f1 = fid(P, m+1)
        if f1 >= .5: break
        m += 1; f0 = f1
    up.append(m+1); bits.append(m+(np.log(.5)-np.log(f0))/(np.log(f1)-np.log(f0)))
json.dump(dict(n_eff=ne, bits=bits, upper=up, lower=lo), open(f'records/two_{n}_{kind}_{index}.json', 'w')); print(n, kind, index, "n'", ne, 'upper', up, 'lower', np.round(lo, 2))
