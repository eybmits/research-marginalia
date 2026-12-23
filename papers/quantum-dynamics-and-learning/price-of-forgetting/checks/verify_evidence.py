"""Re-checks Table II of the paper and the run lengths quoted in Sec. VIII ("Where the difficulty lies").
Loads every records/*.json written by relsearch.py, tstar_search.py and radius_test.py, recomputes the forgetting time
T*, the number N of pure sign-free states and, where recorded, the radius rho of each saved reservoir, and prints the
table rows for u >= 3. For the reservoir with the longest T* in each row it also prints the profile r = u - dim I of a
longest non-synchronizing word and the longest run of consecutive steps that any word spends at r = 1 (Kraus rank 2).
The rows for u = 2 come from `python3 relations.py exhaust2`. Only files marked complete are used.
Usage: python3 verify_evidence.py"""
import json, glob, os, math, collections, functools, sys
from relations import Space, analyse
import relsearch_lib as RL
sys.setrecursionlimit(1000000)
here=os.path.dirname(os.path.abspath(__file__))

def rank_profile(sp,Rs):
    """profile of r along the lexicographically first longest non-synchronizing word, and the longest run at r = 1"""
    u=sp.u; idx={():0}; states=[()]; q=[()]
    while q:
        H=q.pop()
        for R in Rs:
            T=sp.apply(R,H)
            if T not in idx: idx[T]=len(states); states.append(T); q.append(T)
    dim=[len(H) for H in states]
    succ=[[idx[sp.apply(R,H)] for R in Rs] for H in states]
    @functools.lru_cache(None)
    def depth(x):                       # non-pure states on the longest path that starts at x
        return 1+max([depth(y) for y in succ[x] if dim[y]<u],default=0)
    @functools.lru_cache(None)
    def run1(x):                        # states at r = 1 on the longest path that starts at x and stays at r = 1
        return 1+max([run1(y) for y in succ[x] if dim[y]==u-1],default=0)
    x=0; prof=[u-dim[0]]
    while True:
        nxt=[y for y in succ[x] if dim[y]<u and depth(y)==depth(x)-1]
        if not nxt: break
        x=nxt[0]; prof.append(u-dim[x])
    longest_run=max([run1(x) for x in range(len(states)) if dim[x]==u-1],default=0)
    return depth(0),prof,longest_run

rows=collections.defaultdict(lambda: {'N':0,'T':0,'rho':None,'Trels':None,'T_of_N':None,'N_of_T':None,'T_of_rho':None,'N_of_rho':None}); checked=0; skipped=[]
for f in sorted(glob.glob(os.path.join(here,'records','*.json'))):
    d=json.load(open(f))
    if not d.get('complete'): skipped.append(os.path.basename(f)); continue
    u,k=d['u'],d['k']; sp=Space(u); RL.init(sp,u)
    for key,r in d['records'].items():
        Rs=[tuple(g) for g in r['rels']]; assert len(Rs)==k
        T,N=analyse(sp,Rs)
        assert (T,N)==(r['T'],r['N']), (os.path.basename(f),key,(T,N),(r['T'],r['N']))
        row=rows[(u,k)]
        if N>row['N'] or (N==row['N'] and T<row['T_of_N']): row['N']=N; row['T_of_N']=T
        if T>row['T'] or (T==row['T'] and N>row['N_of_T']): row['T']=T; row['Trels']=Rs; row['N_of_T']=N
        if 'rho' in r:
            rho=RL.radius(Rs); assert rho==r['rho'], (os.path.basename(f),key,rho,r['rho'])
            if row['rho'] is None or rho>row['rho'] or (rho==row['rho'] and T>row['T_of_rho']):
                row['rho']=rho; row['T_of_rho']=T; row['N_of_rho']=N
        checked+=1
if skipped: print("skipped incomplete runs:",", ".join(skipped))
print(f"re-checked {checked} saved reservoirs: every recorded T*, N and radius reproduced")
print(f"{'u':>2} {'k':>2} {'best N':>7} {'log2(N)/u':>10} {'longest T*':>11} {'largest rho':>12}")
for (u,k),r in sorted(rows.items()):
    print(f"{u:>2} {k:>2} {r['N']:>7} {math.log2(r['N'])/u:>10.2f} {r['T']:>11} {r['rho'] if r['rho'] is not None else '--':>12}")
print("\nsaved reservoirs with the most states, the longest forgetting time and the largest radius in each row")
for (u,k),r in sorted(rows.items()):
    extra=f"; largest radius rho={r['rho']} (T*={r['T_of_rho']}, N={r['N_of_rho']})" if r['rho'] is not None else ""
    print(f"u={u} k={k}: most states N={r['N']} (T*={r['T_of_N']}); longest forgetting time T*={r['T']} (N={r['N_of_T']}){extra}")
print("\nreservoir with the longest T* in each row: r = u - dim I after 0, 1, ... letters of a longest")
print("non-synchronizing word, and the longest run of consecutive steps that any word spends at r = 1")
for (u,k),r in sorted(rows.items()):
    sp=Space(u); T,prof,run=rank_profile(sp,r['Trels']); assert T==r['T']
    print(f"u={u} k={k} T*={T}: profile {''.join(map(str,prof))}; longest run at r=1: {run} steps")
