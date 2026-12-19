"""Hill-climbing search over stabilizer reservoirs with k letters that forget on every input word, written as
Lagrangian relations on u memory qubits. It maximises the number N of reachable pure sign-free states.
Usage: python3 relsearch.py u k candidates seed
A run is deterministic given its arguments. The reservoirs holding the records (largest N, longest T*) are saved
to records/relsearch_u<u>_k<k>_s<seed>.json, which verify_evidence.py re-checks."""
import random, sys, math
from relations import Space, analyse
import relsearch_lib as RL
u,k,budget,seed=map(int,sys.argv[1:5]); random.seed(seed); sp=Space(u); RL.init(sp,u)
rec=RL.Records('relsearch',u,k,seed,budget,('N','T'))
cur=[RL.seed_shift(a,k) for a in range(k)]; T,N=analyse(sp,cur); best=(N,T,cur); curN=N; rec.update(cur,N=N,T=T)
print(f"u={u} k={k} seed={seed}: shift-register seed N={N} T*={T}; max possible {math.prod(2**j+1 for j in range(1,u+1))}",flush=True)
hist={}
for it in range(1,budget+1):
    if it%max(1,budget//5)==0: print(f"  [{it:8d}] max N by T*: "+", ".join(f"{a}:{b}" for a,b in sorted(hist.items())),flush=True)
    if random.random()<0.002: cand=[RL.randrel() for _ in range(k)] if random.random()<0.5 else [RL.seed_shift(a,k) for a in range(k)]
    else:
        cand=list(cur); i=random.randrange(k)
        for _ in range(random.choice([1,1,1,2,3])): cand[i]=RL.mutate(cand[i])
    T,N=analyse(sp,cand,cap=20000)
    if T is None: continue
    hist[T]=max(hist.get(T,0),N)
    if N>=curN or random.random()<0.01: cur=cand; curN=N
    if N>best[0]: best=(N,T,cand); print(f"  [{it:8d}] new best N={N} (log2 {math.log2(N):.2f}) at T*={T}",flush=True)
    if rec.update(cand,N=N,T=T): rec.save({'max_N_by_T':hist})
rec.save({'max_N_by_T':hist},final=True)
print(f"done: {budget} candidates; best N={best[0]} (log2 {math.log2(best[0]):.2f}) at T*={best[1]}; longest T*={rec.best['T']['T']} (N={rec.best['T']['N']}); "
      "max N by T*: "+", ".join(f"{a}:{b}" for a,b in sorted(hist.items())),flush=True)
