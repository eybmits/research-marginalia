"""Hill-climbing search over stabilizer reservoirs that forget on every input word (Lagrangian relations on u
memory qubits, k letters) for the LONGEST forgetting time T*. If T* = O(u), Theorem 10 gives log2 N <= b T* = O(u),
i.e. Conjecture A.
Usage: python3 tstar_search.py u k candidates seed
A run is deterministic given its arguments. The reservoirs holding the records (longest T*, largest N) are saved
to records/tstar_search_u<u>_k<k>_s<seed>.json, which verify_evidence.py re-checks."""
import random, sys
from relations import Space, analyse
import relsearch_lib as RL
u,k,budget,seed=map(int,sys.argv[1:5]); random.seed(seed); sp=Space(u); RL.init(sp,u)
rec=RL.Records('tstar_search',u,k,seed,budget,('N','T'))
cur=[RL.seed_shift(a,k) for a in range(k)]; T,N=analyse(sp,cur); best=(T,N,cur); curT=T; rec.update(cur,N=N,T=T)
print(f"u={u} k={k} seed={seed}: shift-register seed T*={T} N={N}",flush=True)
hist={}
for it in range(1,budget+1):
    if random.random()<0.002: cand=[RL.randrel() for _ in range(k)]
    else:
        cand=list(cur); i=random.randrange(k)
        for _ in range(random.choice([1,1,1,2,3])): cand[i]=RL.mutate(cand[i])
    T,N=analyse(sp,cand,cap=20000)
    if T is None: continue
    hist[T]=max(hist.get(T,0),N)
    if T>=curT or random.random()<0.02: cur=cand; curT=T
    if T>best[0]: best=(T,N,cand); print(f"  [{it:8d}] new best T*={T} (N={N})",flush=True)
    if rec.update(cand,N=N,T=T): rec.save({'max_N_by_T':hist})
rec.save({'max_N_by_T':hist},final=True)
print(f"done: {budget} candidates; best T*={best[0]} (N={best[1]}); largest N={rec.best['N']['N']} (T*={rec.best['N']['T']}); "
      "max N by T*: "+", ".join(f"{a}:{b}" for a,b in sorted(hist.items())),flush=True)
