"""Decay rate gamma_2 of the second moment (section on linear growth): fit log(M-1) = const - 2 gamma_2 L over the L with
0.01 < M-1 < 1, for every circuit in records/moment_n_T.json.  Also prints the late-time loss of M-1 per step, 1 - exp(-2 gamma_2)."""
import json, numpy as np
for n in (6, 8, 10):
    out = []
    for r in json.load(open(f'records/moment_{n}_T.json'))['rows']:
        e = np.array(r)-1; L = np.arange(1, len(e)+1); lo = np.flatnonzero(e < 1)[0]; bad = np.flatnonzero(e[lo:] <= .01); hi = lo+bad[0] if len(bad) else len(e)
        out.append(-np.polyfit(L[lo:hi], np.log(e[lo:hi]), 1)[0]/2)
    print(f"n={n}: {len(out)} circuits, gamma_2 = "+' '.join(f'{g:.3f}' for g in sorted(out))+"   loss of M-1 per step: "+' '.join(f'{1-np.exp(-2*g):.0%}' for g in sorted(out)))
