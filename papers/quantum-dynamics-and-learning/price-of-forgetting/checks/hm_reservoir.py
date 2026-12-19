"""Hidden-matching reservoir (paper: Definition 19, Theorem 20(i), (ii)): exact simulation at small sizes.

Memory registers: index I (l qubits, N = 2^l values), flag F, answer A, clock C (P = 2N values).
Measured qubits per step (reinitialized to |0>): q1, q2, q3, q4.  Letters a = (i, j, w) in [N]x[N]x{0,1}.
One step with clock value t, then t -> t+1 mod P:
  t = 0              : q4 ^= 1 (wrap flag); swap F<->q1, A<->q2 (readout of the previous block, F, A reset)
  1 <= t <= l        : swap I_{t-1}<->q3 (old bit is measured), then H on I_{t-1}   (refresh)
  l+1 <= t <= l+N    : phase (-1)^w on |t-l-1>_I                                    (Alice: x_{t-l-1} = w)
  l+N+1 <= t <= l+N+N/4 : if i != j: F ^= [I in {i,j}]; two-level map V_{ij,w} on I; A ^= [I == j]   (Bob)
  otherwise          : idle
V_{ij,w}: (|i> + (-1)^w |j>)/sqrt2 -> |i>,  (|i> - (-1)^w |j>)/sqrt2 -> |j>.
Checks: (1) uniform forgetting: rank K_{w,r} <= 1 for words of length T* = 2N + l, and a rank-2 example at T* - 1
    (clock starts at 1, so the first wrap is at step P-1 and the last index bit is not re-refreshed; the flag/answer
    qubits F, A of the initial state then leave a trace in that bit, because F, A are only reset at the wrap);
(2) on promise inputs of alpha-partial matching (alpha = 1/4) the readout is (1, b) w.p. 1/2 and (0, 0) w.p. 1/2."""
import numpy as np, sys, itertools
rng = np.random.default_rng(11)

def make(l):
    N = 2**l; P = 2*N; E = N//4
    assert l + N + E + 1 <= P
    return N, P, E

def step(psi, a, o, l):
    """Apply Kraus operator K_{a,o} to a memory vector psi of shape (P, N, 2, 2) = (clock, I, F, A)."""
    N, P, E = make(l)
    i, j, w = a; q1, q2, q3, q4 = o
    out = np.zeros_like(psi)
    for t in range(P):
        blk = psi[t]
        if not np.any(blk): continue
        new = np.zeros_like(blk)
        if t == 0:
            if q3 == 0 and q4 == 1:
                new[:, 0, 0] = blk[:, q1, q2]                 # F, A measured (outcome q1, q2) and reset
        elif t <= l:
            if q1 == 0 and q2 == 0 and q4 == 0:
                b = t - 1                                      # bit b of the index (bit 0 = least significant)
                idx = np.arange(N); sel = ((idx >> b) & 1) == q3
                v = blk[sel]                                   # amplitudes with old bit = q3, indexed by the other bits
                base = idx[sel] & ~(1 << b)
                new[base] += v / np.sqrt(2); new[base | (1 << b)] += v / np.sqrt(2)
        elif t <= l + N:
            if o == (0, 0, 0, 0):
                new = blk.copy(); new[t - l - 1] *= (-1)**w
        elif t <= l + N + E:
            if o == (0, 0, 0, 0):
                new = blk.copy()
                if i != j:
                    s = (-1)**w
                    # F ^= [I in {i,j}]
                    for k in (i, j): new[k] = new[k][::-1, :].copy()
                    # V_{ij,w} on the {i,j} subspace (acts identically for each (F,A))
                    vi, vj = new[i].copy(), new[j].copy()
                    new[i] = (vi + s*vj)/np.sqrt(2); new[j] = (vi - s*vj)/np.sqrt(2)
                    # A ^= [I == j]
                    new[j] = new[j][:, ::-1].copy()
        else:
            if o == (0, 0, 0, 0): new = blk.copy()
        out[(t + 1) % P] = new
    return out

OUTS = list(itertools.product((0, 1), repeat=4))

def sample_run(psi, word, l):
    rec = []
    for a in word:
        probs = []; cands = []
        for o in OUTS:
            ph = step(psi, a, o, l); p = np.vdot(ph, ph).real
            if p > 1e-14: probs.append(p); cands.append((o, ph))
        probs = np.array(probs); probs /= probs.sum()
        k = rng.choice(len(cands), p=probs); o, ph = cands[k]
        rec.append(o); psi = ph / np.linalg.norm(ph)
    return rec

def kraus_rank(word, rec, l):
    """Rank of K_{w,r}: all D basis vectors are propagated at once (trailing batch axis)."""
    N, P, E = make(l); D = P*N*4
    v = np.eye(D, dtype=complex).reshape(P, N, 2, 2, D)
    for a, o in zip(word, rec): v = step(v, a, o, l)
    s = np.linalg.svd(v.reshape(D, D), compute_uv=False)
    if s[0] < 1e-12: return 0
    return int(np.sum(s > 1e-9*s[0]))

def random_state(l):
    N, P, E = make(l)
    v = rng.normal(size=(P, N, 2, 2)) + 1j*rng.normal(size=(P, N, 2, 2))
    return v/np.linalg.norm(v)

def rand_letter(N): return (int(rng.integers(N)), int(rng.integers(N)), int(rng.integers(2)))

def forgetting_check(l, trials):
    N, P, E = make(l); Ts = P + l
    ranks = []
    for _ in range(trials):
        word = [rand_letter(N) for _ in range(Ts)]
        rec = sample_run(random_state(l), word, l)
        ranks.append(kraus_rank(word, rec, l))
    # rank-2 example at T* - 1: start at clock 1, x = 0, one edge (0,1,w=0), all later letters idle; record all zeros
    # except the wrap flag.  After Bob's phase, index 0 carries (F,A) ^= (1,0) and index N/2 carries (F,A) unchanged; these
    # two indices differ only in the last bit, which the truncated refresh does not measure, so the initial (F,A) survives.
    word = [(0, 0, 0)]*(Ts - 1)
    word[l + N] = (0, 1, 0)                       # step l+N has clock l+N+1: the first Bob step
    rec = [(0, 0, 0, 0)]*(Ts - 1); rec[P - 1] = (0, 0, 0, 1)
    r_short = kraus_rank(word, rec, l)
    return Ts, ranks, r_short

def promise_check(l, trials):
    N, P, E = make(l)
    worst = 0.0
    for _ in range(trials):
        x = rng.integers(2, size=N); b = int(rng.integers(2))
        perm = rng.permutation(N); M = [(int(perm[2*e]), int(perm[2*e+1])) for e in range(E)]
        w = [int(x[i] ^ x[j] ^ b) for i, j in M]
        word = [(0, 0, 0)]*(l + 1) + [(0, 0, int(xi)) for xi in x] + [(i, j, wl) for (i, j), wl in zip(M, w)]
        word += [(0, 0, 0)]*(P - len(word))
        psi = np.zeros((P, N, 2, 2), complex); psi[0, 0, 0, 0] = 1          # all qubits |0>, clock 0
        for a in word:                                                    # the record of the block is deterministic
            o_det = None
            for o in OUTS:
                ph = step(psi, a, o, l)
                if np.vdot(ph, ph).real > 1e-12:
                    assert o_det is None, "record not deterministic"; o_det = o; nxt = ph
            psi = nxt
        law = {}
        for o in OUTS:                                                    # readout step (clock 0 of the next block)
            ph = step(psi, (0, 0, 0), o, l); p = np.vdot(ph, ph).real
            if p > 1e-12: law[o[:2]] = law.get(o[:2], 0) + p
        target = {(1, b): 0.5, (0, 0): 0.5}
        dev = sum(abs(law.get(k, 0) - target.get(k, 0)) for k in set(law) | set(target))
        worst = max(worst, dev)
    return worst

if __name__ == "__main__":
    for l in (2, 3, 4):
        N, P, E = make(l)
        print(f"N={N}: memory qubits u={2*l+3} (dim {P*N*4}), measured m=4, period P={P}", flush=True)
        dev = promise_check(l, 40)
        print(f"  promise inputs, 40 random instances: max |readout law - (1/2 on (1,b), 1/2 on (0,0))|_1 = {dev:.2e}", flush=True)
        trials = 30 if l <= 3 else 8
        Ts, ranks, r_short = forgetting_check(l, trials)
        print(f"  T* = 2N+l = {Ts}: ranks of K_(w,r) over {trials} random words/records = {sorted(set(ranks))}; "
              f"length T*-1, late wrap (constructed record): rank {r_short}", flush=True)
