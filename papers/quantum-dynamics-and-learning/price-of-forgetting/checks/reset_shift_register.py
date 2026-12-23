"""Conjugate-coding delay line (paper: Definition 13, Theorem 14).
n = L+1 qubits on a ring, u = L memory qubits; letters (beta, s), beta in {Z,X,Y}, s in {0,1} (6 letters). The input
acts only on the reinitialized qubit, where it selects both the prepared state and the measurement basis.
One step with letter (beta, s): reset the qubit at position 0 (measured last step) to |0>, prepare the
beta-eigenstate with sign s there, shift the ring by one, apply V_beta^dagger at position 0, measure Z there.
So the qubit written at step t is read at step t+L in the basis of the letter at that step.
Checks, for three random mixed initial states of all n qubits:
    (1) after every word of length L and every record the conditional state does not depend on the initial state,
        whereas after words of length L-1 it does (so T* = L); the law of all outputs after step L, unconditioned on
        the first L outcomes, does not depend on it either;
    (2) number of causal states = 6^L;
    (3) a classical model with 2 bits per stored qubit reproduces every output distribution exactly, for the
        maximally mixed initial memory (uniform hidden values) and for |0...0> (hidden values with Z-answer 0)."""
import numpy as np, math, itertools
rng = np.random.default_rng(7)
H1 = np.array([[1, 1], [1, -1]]) / math.sqrt(2); S1 = np.diag([1, 1j]); I2 = np.eye(2); X1 = np.array([[0, 1], [1, 0]])
V = [np.eye(2, dtype=complex), H1.astype(complex), S1 @ H1]
LET = [(b, s) for b in range(3) for s in range(2)]
def embed(g, q, n):
    M = np.array([[1]])
    for i in range(n): M = np.kron(M, g if i == q else I2)
    return M
def shift(n):
    d = 2**n; U = np.zeros((d, d))
    for x in range(d):
        bits = [(x >> (n-1-i)) & 1 for i in range(n)]; nb = [bits[-1]] + bits[:-1]
        U[sum(b << (n-1-i) for i, b in enumerate(nb)), x] = 1
    return U
def unitaries(L):
    n = L+1; Sh = shift(n)
    return [embed(V[b].conj().T, 0, n) @ Sh @ embed(V[b] @ np.linalg.matrix_power(X1, s), 0, n) for b, s in LET]
def masks(n):
    d = 2**n; return [((np.arange(d) >> (n-1)) & 1) == o for o in (0, 1)]
# ---------- (1) forgetting, with density matrices ----------
def reset(rho, n):
    d = 2**n; r = rho.reshape(2, d//2, 2, d//2); sig = r[0, :, 0, :] + r[1, :, 1, :]
    out = np.zeros((2, d//2, 2, d//2), complex); out[0, :, 0, :] = sig; return out.reshape(d, d)
def branches_rho(rho0, word, Us, n):
    mk = masks(n); br = {(): rho0}
    for a in word:
        new = {}
        for rec, r in br.items():
            r2 = Us[a] @ reset(r, n) @ Us[a].conj().T
            for o in (0, 1):
                P = np.diag(mk[o].astype(float)); x = P @ r2 @ P
                if np.trace(x).real > 1e-12: new[rec + (o,)] = x
        br = new
    return br
def random_rho(d):
    G = rng.normal(size=(d, d)) + 1j*rng.normal(size=(d, d)); R = G @ G.conj().T; return R / np.trace(R)
def state_spread(L, Us, starts, length):
    """largest difference between the conditional states reached from the given starts, over all words of the given
    length and all records that have positive probability from every start"""
    n = L+1; worst = 0.0
    for word in itertools.product(range(6), repeat=length):
        brs = [branches_rho(r0, word, Us, n) for r0 in starts]
        for rec in set(brs[0]) & set(brs[1]) & set(brs[2]):
            ss = [br[rec] / np.trace(br[rec]).real for br in brs]
            worst = max(worst, max(np.abs(ss[0] - s).max() for s in ss[1:]))
    return worst
def check_forgetting(L, Us, extra=2):
    n = L+1; d = 2**n; starts = [random_rho(d) for _ in range(3)]
    sync = state_spread(L, Us, starts, L)               # should vanish: every word of length L synchronizes
    before = state_spread(L, Us, starts, L-1)           # should not: words of length L-1 do not
    worst_state = worst_law = 0.0
    for word in itertools.product(range(6), repeat=L+1+extra):
        brs = [branches_rho(r0, word, Us, n) for r0 in starts]
        laws = []
        for br in brs:
            law = {}
            for rec, x in br.items():
                key = rec[L:]                       # outputs from step L+1 on
                law[key] = law.get(key, 0) + np.trace(x).real
            laws.append(law)
            keys = set(laws[0]) | set(law)
            worst_law = max(worst_law, max(abs(laws[0].get(k, 0) - law.get(k, 0)) for k in keys))
        for rec in set(brs[0]) & set(brs[1]) & set(brs[2]):
            ss = [br[rec] / np.trace(br[rec]).real for br in brs]
            worst_state = max(worst_state, max(np.abs(ss[0] - s).max() for s in ss[1:]))
    return max(sync, worst_state), worst_law, before
# ---------- (2) causal states, pure-state exploration ----------
def canon(Vv):
    nz = np.abs(Vv) > 1e-9; first = nz.argmax(1); W = Vv / Vv[np.arange(len(Vv)), first][:, None]
    code = ((np.rint(W.real*2).astype(np.int8)+2) + 5*(np.rint(W.imag*2).astype(np.int8)+2)).astype(np.uint8)
    return W, [r.tobytes() for r in code]
def reset_pure(n):
    d = 2**n; R = np.zeros((d, d))
    for x in range(d): R[x & ((1 << (n-1)) - 1), x] = 1    # |o>|rest> -> |0>|rest>, valid on Z-eigenstates at position 0
    return R
def causal(L, Us):
    n = L+1; d = 2**n; mk = masks(n); R0 = reset_pure(n); Ts = [U @ R0 for U in Us]
    v0 = np.zeros((1, d), complex); v0[0, 0] = 1; W0, k0 = canon(v0); index = {k0[0]: 0}; states = [W0[0]]; frontier = W0
    while len(frontier):
        new = []
        for T in Ts:
            W = frontier @ T.T
            for m in mk:
                N = W*m; N = N[np.abs(N).sum(1) > 1e-9]
                if not len(N): continue
                Wc, ks = canon(N)
                for r, k in zip(Wc, ks):
                    if k not in index: index[k] = len(states); states.append(r); new.append(r)
        frontier = np.array(new) if new else np.zeros((0, d), complex)
    S = np.array(states); N = len(S); succ = -np.ones((N, len(Ts)*2), np.int64)
    for a, T in enumerate(Ts):
        W = S @ T.T
        for o, m in enumerate(mk):
            Nn = W*m; alive = np.abs(Nn).sum(1) > 1e-9
            if alive.any():
                _, ks = canon(Nn[alive]); succ[np.where(alive)[0], a*2+o] = [index[k] for k in ks]
    _, lab = np.unique(succ >= 0, axis=0, return_inverse=True); lab = lab.ravel(); nc = lab.max()+1
    while True:
        sl = np.where(succ >= 0, lab[np.maximum(succ, 0)], -1)
        _, l2 = np.unique(np.concatenate([lab[:, None], sl], axis=1), axis=0, return_inverse=True); l2 = l2.ravel()
        if l2.max()+1 == nc: break
        lab = l2; nc = l2.max()+1
    return N, nc
# ---------- (3) classical model, 2 bits per stored qubit ----------
EVEN = [(0, 0, 0), (0, 1, 1), (1, 0, 1), (1, 1, 0)]
def classical_dist(L, word, mixed):
    """hidden values uniform on EVEN (maximally mixed memory) or on the values with Z-answer 0 (memory |0...0>)"""
    vals = EVEN if mixed else [t for t in EVEN if t[0] == 0]; st0 = {}
    for combo in itertools.product(vals, repeat=L): st0[combo] = st0.get(combo, 0) + len(vals)**-L
    outs = {(): st0}
    for a in word:
        b, s = LET[a]; new = {}
        for rec, sts in outs.items():
            for stored, p in sts.items():
                for fresh in [t for t in EVEN if t[b] == s]:
                    st = stored + (fresh,); out = st[0][b]; rest = st[1:]
                    dd = new.setdefault(rec + (out,), {}); dd[rest] = dd.get(rest, 0) + p*0.5
        outs = new
    return {rec: sum(s.values()) for rec, s in outs.items()}
def quantum_dist(L, word, Us, mixed):
    """record distribution for the memory in |0...0> or, as the uniform mixture of basis states, maximally mixed"""
    if mixed:
        tot = {}
        for x in range(2**L):
            for rec, p in quantum_dist_from(L, word, Us, x).items(): tot[rec] = tot.get(rec, 0) + p / 2**L
        return tot
    return quantum_dist_from(L, word, Us, 0)
def quantum_dist_from(L, word, Us, x0):
    n = L+1; d = 2**n; mk = masks(n); R0 = reset_pure(n)
    psi = np.zeros(d, complex); psi[x0] = 1; br = {(): psi}     # x0 < 2^L: position 0 is |0>, memory in basis state x0
    for a in word:
        new = {}
        for rec, v in br.items():
            w = Us[a] @ (R0 @ v)
            for o, m in enumerate(mk):
                x = w*m
                if np.abs(x).sum() > 1e-9: new[rec + (o,)] = x
        br = new
    return {rec: float(np.vdot(v, v).real) for rec, v in br.items()}
print("state diff: conditional states after length L and later; length L-1: the same after words of length L-1;")
print("law diff: law of the outputs after step L; last column: classical 2L-bit model, max |P_quantum - P_classical|")
print(f"{'L':>2} {'qubits':>6} {'state diff':>10} {'length L-1':>10} {'law diff':>9} {'causal':>7} {'6^L':>5} {'bits':>6} | classical model", flush=True)
for L in (1, 2, 3):
    Us = unitaries(L)
    ws, wl, wb = check_forgetting(L, Us, extra=2 if L == 1 else 1)
    N, nc = causal(L, Us)
    wlen = L+3 if L <= 2 else L+2; worst = 0.0
    for word in itertools.product(range(6), repeat=wlen):
        for mixed in (True, False):
            q = quantum_dist(L, word, Us, mixed); c = classical_dist(L, word, mixed)
            worst = max(worst, max(abs(q.get(k, 0) - c.get(k, 0)) for k in set(q) | set(c)))
    print(f"{L:>2} {L+1:>6} {ws:>10.1e} {wb:>10.2f} {wl:>9.1e} {nc:>7} {6**L:>5} {math.log2(nc):>6.2f} | {worst:.1e} over all {6**wlen} words of length {wlen}, both starts", flush=True)
