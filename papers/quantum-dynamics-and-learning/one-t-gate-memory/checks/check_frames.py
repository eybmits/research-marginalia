"""Second moments used in the random-frame lemma.  v uniform on the unit sphere of C^d, d = D N, N = 2^rho E.  A = N Y^+ Y, p columns.
Exact values claimed: E tr A/p = 1 and E tr A^2/p = d/(d+1) * (1 + c/D), c = E (A), 2E (B), 2E+1 (C, SO), 2E-1 (D, USp).
Also sqrt(N) s = E tr A^{1/2}/p must be >= 1 - (2E+1)/(2D).   And the numbers quoted in the Letter."""
import numpy as np
from math import log, log2, sqrt
rng = np.random.default_rng(5)
def run(D, E, rho, S=20000):
    N = 2**rho*E; d = D*N; g = rng.normal(size=(S, 2*d)); g /= np.linalg.norm(g, axis=1)[:, None]; v = (g[:, :d]+1j*g[:, d:]).reshape(S, 2**rho, D, E)
    a = v[:, 0]; J = np.kron(np.array([[0, -1], [1, 0]]), np.eye(D//2)); Y = {'A': (a, E)}
    if rho: Y['B'] = (np.concatenate([a, v[:, 1].conj()], 2), 2*E)
    Y['C'] = (np.sqrt(2)*np.concatenate([a.real, a.imag], 2), 2*E+1); Y['D'] = (np.concatenate([a, J@a.conj()], 2), 2*E-1)
    for k, (y, c) in Y.items():
        w = np.linalg.eigvalsh(N*np.swapaxes(y.conj(), 1, 2)@y).clip(0); p = w.shape[1]
        print(f"D={D} E={E} rho={rho} {k}: trA/p {w.sum(1).mean()/p:.4f} (1)  trA2/p {(w**2).sum(1).mean()/p:.4f} ({d/(d+1)*(1+c/D):.4f})  sqrtN s {np.sqrt(w).sum(1).mean()/p:.4f} >= {1-(2*E+1)/(2*D):.4f}")
for a in ((8, 1, 0), (16, 1, 1), (16, 2, 1), (16, 4, 0)): run(*a)
def closed(n, j, F):
    d = 2.**n; E = 2.**j; D = 2.**(n-j); Fe = F*(1-(2*E+1)/D); s = sqrt(d*Fe)/(1-Fe); return d*np.log1p(Fe/(1-Fe))/log(2), log2(4/3*(4*s+1))
for F, name in ((.5, 'F=1/2'), ((.5-log(1.5))/(60*log(2)), 'S=1/2')):
    a, b = closed(60, 6, F); print(name, F, 'n=60, j<=6: bits >=', a, '-', b, ' vs 2^60 log2 1/(1-F) =', 2.**60*np.log1p(F/(1-F))/log(2))
n = 60; print('excluded fraction n=60 (generic condition):', 2.**n*sum(r/2+1 for r in range(2*n+1))/(2.**(2*n-1)-2))
for n in (20, 30, 60): print(n, 'loss in bits at j=6, F=1/2:', 2.**n-closed(n, 6, .5)[0]+closed(n, 6, .5)[1])
