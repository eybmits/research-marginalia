"""Long-series moments M_k = max_phi E_x |<phi|psi_x>|^{2k} for circuits that lose qubits, against the bound of the memory theorem
   M_k <= eta^{-2k} / binom(d+k-1,k),  eta^2 >= 1-(2E+1)/D   (only for circuits with S0 cap W^perp = 0 and a regular type).
phi is optimised on one half of the sample and evaluated on the other half.     usage: check_longtime.py n draws seed"""
import sys, numpy as np
from math import comb
from f2 import Span, cyclic
from circuits import Lab
n, draws, seed = map(int, sys.argv[1:4]); L = Lab(n, 5000+seed); S = L.S; d = L.d; N = 60000; T = 260; done = 0; z = L.z
def rank(rows):
    R = Span(); return sum(R.add(v) for v in rows)
orig = S.random_matrix
while done < draws:
    M = orig(); B = cyclic(S, M, z).vecs(); w = len(B); r2 = rank([sum(S.w(a, b) << j for j, b in enumerate(B)) for a in B]); np_ = r2//2; rho = w-r2; e = n-np_-rho
    if np_ < 3 or np_ == n or rank([sum(S.w(1 << (n+i), b) << j for j, b in enumerate(B)) for i in range(n)]) < n: continue
    O = [z]; v = S.ap(M, z)
    while v != z: O.append(v); v = S.ap(M, v)
    Bs = set(O); todo = list(O)
    while todo:
        b = todo.pop()
        for a in O:
            if S.w(a, b) and (a ^ b) not in Bs: Bs.add(a ^ b); todo.append(a ^ b)
    D = 2**np_; typ = {2**rho*(D*D-1): 'SU', 2**rho*D*(D-1)//2: 'SO', 2**rho*D*(D+1)//2: 'USp'}
    if rho: typ[2**(rho-1)*(D*D-1)] = 'SU2'
    if len(Bs) not in typ: continue
    S.random_matrix = lambda: M; C, ne, case = L.clifford(); S.random_matrix = orig
    if case != 'continuous': continue
    U = (L.Tdiag[:, None]*C).T.astype(np.complex64); P = np.zeros((N, d), np.complex64); P[:, 0] = 1; Kd = L.Kdiag.astype(np.float32)
    for t in range(T): P = P@U; P[L.np.integers(0, 2, N) == 1] *= Kd
    A, H = P[:N//2], P[N//2:]; E = 2**e; row = []
    for k in (1, 2, 3, 4):
        best = 0
        for s in range(6):
            f = L.np.normal(size=d)+1j*L.np.normal(size=d) if s < 5 else A[0].copy(); f = f/np.linalg.norm(f)
            for _ in range(60):
                o = A@f.conj(); f = ((abs(o)**(2*k-2)*o.conj())[None, :]@A.conj())[0].conj(); f = f/np.linalg.norm(f)
            best = max(best, float(np.mean(abs(H@f.conj())**(2*k))))
        row.append(best*comb(d+k-1, k))
    b = [max(1-(2*E+1)/D, 0) for _ in range(1)][0]
    print(f"n={n} n'={np_} rho={rho} E={E} {typ[len(Bs)]:4s} M_k*binom, k=1..4: "+' '.join(f"{v:.3f}" for v in row)+"   bound "+' '.join(f"{b**-k:.1f}" if b else 'none' for k in (1, 2, 3, 4)), flush=True); done += 1
