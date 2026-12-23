"""Figures 2 and 3 of the Letter.  Reads records/, writes ../figures/."""
import json, glob, numpy as np, matplotlib as mpl
mpl.use('Agg'); import matplotlib.pyplot as plt
from collections import Counter
mpl.rcParams.update({'font.family': 'serif', 'font.serif': ['STIXGeneral'], 'mathtext.fontset': 'stix', 'font.size': 8.5, 'axes.labelsize': 8.5,
    'xtick.labelsize': 7.5, 'ytick.labelsize': 7.5, 'axes.linewidth': .6, 'lines.linewidth': 1.4, 'xtick.direction': 'in', 'ytick.direction': 'in',
    'xtick.major.width': .6, 'ytick.major.width': .6, 'pdf.fonttype': 42, 'axes.spines.top': False, 'axes.spines.right': False})
TG, CL, REF, INK = '#1f5fa8', '#d1603d', '#777777', '#333333'
def tag(ax, s, x=-.2): ax.text(x, 1.02, s, transform=ax.transAxes, fontsize=9, fontweight='bold', va='bottom')

# ---------- Fig. 2
f, (a, b) = plt.subplots(1, 2, figsize=(3.4, 1.95)); n = np.arange(20, 81)
def need(h, F=.5):   # max over k of log2 binom(h+k-1,k) - k log2(1/F), Eq. (7)
    from math import lgamma, log
    if h > 2**20: return h*np.log2(1/(1-F))-np.log2(4/3*(4*np.sqrt(h*F)/(1-F)+1))
    k = np.arange(0, 4*h+20); return max((lgamma(h+q)-lgamma(q+1)-lgamma(h))/log(2)+q*np.log2(F) for q in k)
low = np.array([need(2.**q) for q in n]); D6 = 2.**(n-6); lo6 = 2.**n*np.log2(1/(1-.5*(1-129/D6)))-np.log2(4/3*(4*np.sqrt(2.**n*.5)/.5+1)); print('fig 2(a): lower/upper at j=6, n=20:', lo6[0]/2**20)
a.semilogy(n, 2.**n, color=TG, lw=1.8); a.semilogy(n, n, color=CL, lw=1.8)
a.set(xlabel='qubits $n$', ylabel='classical bits', xlim=(20, 80), ylim=(1, 1e25), xticks=[20, 40, 60, 80]); a.set_yticks([1, 1e6, 1e12, 1e18, 1e24]); a.minorticks_off()
a.text(43, 3e18, 'one T gate\nper step', color=INK, fontsize=8, ha='center', va='center'); a.text(78, 8e2, 'Clifford only', color=INK, fontsize=8, ha='right'); tag(a, '(a)', -.26)
c = Counter(); tot = 0
for p in sorted(glob.glob('records/spectators_60_*.json')):
    D = json.load(open(p)); tot += D['draws']
    for k, v in D['counts'].items(): c[int(k)] += v
j = np.arange(0, 11); b.semilogy(j, 2.**-(j+1), '-', color=REF, lw=1)
y = np.array([c[k]/tot for k in j]); mid = (y+.5/tot)/(1+1/tot); e = np.sqrt(y*(1-y)/tot+.25/tot**2)/(1+1/tot)   # Wilson 68% interval
b.errorbar(j, y, yerr=[y-(mid-e), mid+e-y], fmt='o', color=TG, ms=3.6, mew=0, lw=.8)
b.text(3.1, .12, '$2^{-(j+1)}$', color=INK, fontsize=8); b.set(xlabel='spectator qubits $j$', ylabel='probability', ylim=(1e-4, 1), xticks=[0, 2, 4, 6, 8, 10]); b.minorticks_off(); tag(b, '(b)', -.27)
f.tight_layout(pad=.3, w_pad=.8); f.savefig('../figures/fig2.pdf'); print('fig 2(b):', tot, 'draws', {int(k): (c[k]/tot, 2.**-(k+1)) for k in j}); print('n-j>=54 at n=60:', sum(v for k, v in c.items() if k <= 6)/tot, 1-2**-7)

# ---------- Fig. 3
f, (a, b) = plt.subplots(1, 2, figsize=(3.4, 2.0)); t = np.arange(1, 37)
for kind, col, lw in (('clifford', CL, .8), ('haar', REF, 1.6), ('T', TG, .8)):
    for r in json.load(open(f'records/moment_10_{kind}.json'))['rows']: a.semilogy(t, r, color=col, lw=lw, alpha=.9)
a.axhline(1, color=INK, lw=.6, ls=':'); a.text(35.5, 1.1e3, 'Clifford', color=INK, fontsize=8, ha='right'); a.text(21, 11, 'one T gate', color=INK, fontsize=8); a.text(.8, 3.2, 'random', color=INK, fontsize=8, va='center')

a.set(xlabel='series length $L$', ylabel='overlap moment $M$', xlim=(0, 36), ylim=(.5, 6e5), xticks=[0, 10, 20, 30]); a.set_yticks([1, 1e2, 1e4]); a.minorticks_off(); tag(a, '(a)', -.24)
R = {k: [json.load(open(p)) for p in sorted(glob.glob(f'records/two_8_{k}_*.json'))] for k in ('T', 'clifford', 'haar')}; t = np.arange(1, 15)
for k, v in R.items(): print('fig 3(b)', k, len(v), 'L=14 lower', [round(r['lower'][-1], 2) for r in v], 'upper', [r['upper'][-1] for r in v], 'mean lower', np.round(np.mean([r['lower'] for r in v], 0), 2))
lo, up = np.mean([r['lower'] for r in R['T']], 0), np.mean([np.minimum(r['upper'], t-1) for r in R['T']], 0)   # L-1 bits are always enough
cl = np.mean([r['lower'] for r in R['clifford']], 0)
b.fill_between(t, lo, up, color=TG, alpha=.2, lw=0); b.plot(t, lo, '-', color=TG, lw=1.2); b.plot(t, up, '-', color=TG, lw=1.2); b.plot(t, cl, '-s', color=CL, ms=2.4, mew=0, lw=1); b.plot(t, t-1, ':', color=INK, lw=.8)
b.text(14.4, 10.4, 'one T', color=INK, fontsize=8, ha='left', va='center'); b.text(14.4, 7, 'Clifford', color=INK, fontsize=8, ha='left', va='center'); b.text(9.2, 11.2, 'store inputs', color=INK, fontsize=8, ha='right', va='center')
b.set(xlabel='series length $L$', ylabel='classical bits', xlim=(0, 14.3), ylim=(-.3, 13.5), xticks=[0, 4, 8, 12], yticks=[0, 4, 8, 12]); tag(b, '(b)', -.22)
f.tight_layout(pad=.3, w_pad=.9); f.savefig('../figures/fig3.pdf')
