"""Uniformly random Clifford C (dense), U = T C, Haar U.  Uses the F2 tools of f2.py."""
import random, numpy as np
from f2 import Sp, Span, cyclic
class Lab:
    def __init__(s, n, seed):
        s.n, s.d = n, 2**n; s.rng = random.Random(seed); s.np = np.random.default_rng(seed); s.S = Sp(n, s.rng)
        s.idx = np.arange(s.d); s.par = np.array([bin(i).count('1') & 1 for i in range(s.d)])
        s.Tdiag = np.where(s.idx & 1, np.exp(1j*np.pi/4), 1); s.z = 1 << n; s.k = 1 << (2*n-1); s.Kdiag = 1-2.*((s.idx >> (n-1)) & 1)
    def pauli(s, v, psi):            # P_v applied to columns of psi
        x, zz = v & s.S.lo, v >> s.n; ph = 1j**(bin(x & zz).count('1'))*(1-2.*s.par[s.idx & zz]); out = np.empty_like(psi); out[s.idx ^ x] = (ph*psi.T).T; return out
    def clifford(s):
        """returns (C, n', case); case is 'continuous' if neither cheap case of Theorem 1 applies, else 'cheap'"""
        n, d, S = s.n, s.d, s.S; M = S.random_matrix(); sg = [s.rng.choice((1, -1)) for _ in range(2*n)]
        psi = s.np.normal(size=d)+1j*s.np.normal(size=d)
        for i in range(n): psi = (psi+sg[n+i]*s.pauli(M[n+i], psi))/2
        psi /= np.linalg.norm(psi); C = np.zeros((d, d), complex); C[:, 0] = psi
        for b in range(1, d):
            i = b.bit_length()-1; C[:, b] = sg[i]*s.pauli(M[i], C[:, b ^ (1 << i)])
        B = cyclic(S, M, s.z).vecs(); m = [[S.w(a, b) for b in B] for a in B]; R = Span(); r = sum(R.add(sum(v << j for j, v in enumerate(row))) for row in m)
        v, odd = s.k, False
        for _ in range(4*n+2): odd |= bool(S.w(s.z, v)); v = S.ap(M, v)
        return C, r//2, 'continuous' if odd and r else 'cheap'
    def haar(s):
        g = s.np.normal(size=(s.d, s.d))+1j*s.np.normal(size=(s.d, s.d)); q, r = np.linalg.qr(g); return q*(np.diag(r)/abs(np.diag(r)))
    def unitary(s, kind, skip_cheap=True):
        if kind == 'haar': return s.haar(), s.n
        while True:
            C, ne, case = s.clifford()
            if kind == 'clifford': return C, ne
            if case == 'continuous' or not skip_cheap: return s.Tdiag[:, None]*C, ne
