"""Radius test: in a stabilizer reservoir that forgets on every input word (Lagrangian relations on u memory qubits,
k letters), is every reachable pure state reached by a SHORT word, of length O(u)? If so, N <= sum_{j<=rho} k^j and
Conjecture A follows. The search hill-climbs on the radius rho, the largest number of letters needed to reach a
pure sign-free state from the maximally mixed state.
Usage: python3 radius_test.py u k candidates seed
A run is deterministic given its arguments. The reservoirs holding the records (largest rho, T* and N) are saved
to records/radius_test_u<u>_k<k>_s<seed>.json, which verify_evidence.py re-checks."""
import random, sys, collections
from relations import Space, analyse
import relsearch_lib as RL
u,k,budget,seed=map(int,sys.argv[1:5]); random.seed(seed); sp=Space(u); RL.init(sp,u)
rec=RL.Records('radius_test',u,k,seed,budget,('rho','T','N'))
cur=[RL.seed_shift(a,k) for a in range(k)]; T,N=analyse(sp,cur); best=(RL.radius(cur),T,N); currho=best[0]
rec.update(cur,rho=best[0],T=T,N=N)
forg=0; hist=collections.defaultdict(int)
for it in range(1,budget+1):
    if random.random()<0.01: cand=[RL.randrel() for _ in range(k)]
    else:
        cand=list(cur); i=random.randrange(k)
        for _ in range(random.choice([1,1,2,3])): cand[i]=RL.mutate(cand[i])
    T,N=analyse(sp,cand,cap=20000)
    if T is None: continue
    forg+=1; rho=RL.radius(cand); hist[rho]=max(hist[rho],T)
    if rho>=currho or random.random()<0.02: cur=cand; currho=rho
    if rho>best[0]: best=(rho,T,N)
    if rec.update(cand,rho=rho,T=T,N=N): rec.save({'max_T_by_radius':dict(hist)})
rec.save({'max_T_by_radius':dict(hist)},final=True)
print(f"u={u} k={k} seed={seed}: {budget} candidates, {forg} forget uniformly; max radius {best[0]} (T*={best[1]}, N={best[2]}); "
      f"longest T*={rec.best['T']['T']}, largest N={rec.best['N']['N']}; max T* seen at each radius: {dict(sorted(hist.items()))}",flush=True)
