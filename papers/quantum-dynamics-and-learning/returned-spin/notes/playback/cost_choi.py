# Written by the checking agent: averaged Choi operator of the probe-only process, compared with the memoryless box (Theorem 8).
import numpy as np, itertools, sys, time
from collections import defaultdict
rng=np.random.default_rng(2)
# exact phase average, sampled sigma. averaged Choi operator of all runs, basis (z's, emitted e's excluding the trivial first bit)
def comb(D,runs,ns):
    H=D//2;q=sum(runs);ne=q-len(runs);dim=2**(q+ne);C=np.zeros((dim,dim))
    perms=itertools.permutations(range(D)) if D==4 else (rng.permutation(D) for _ in range(ns))
    n=0;zs=list(itertools.product((0,1),repeat=q))
    for s in perms:
        n+=1
        for ws in itertools.product(range(H),repeat=len(runs)):
            d=defaultdict(list)
            for z in zs:
                k=0;ms=[];es=[];fin=[]
                for L,w in zip(runs,ws):
                    for t in range(L):
                        x=z[k]*H+w;k+=1;ms.append(x);y=s[x];w=y%H
                        if t<L-1: es.append(y//H)
                    fin.append(y)
                idx=int(''.join(map(str,list(z)+es)),2)
                d[(tuple(sorted(ms)),tuple(fin))].append(idx)
            for v in d.values():
                for a in v:
                    for b in v:C[a,b]+=1
    return C/n/H**len(runs)*2**ne   # box -> identity
def pG(D,runs):
    n=sum(runs)+len(runs);p=1.
    for i in range(n):p*=max(0,1-i/(D/2))
    return p
for D,runs,ns in [(4,(2,),0),(8,(2,),5000),(16,(2,),3000),(32,(2,),2000),(8,(1,1),1500),(16,(1,1),700),(32,(1,1),200),(16,(3,),1200),(32,(3,),600),(32,(2,1),60),(16,(2,1),200),(64,(3,),300)]:
    t=time.time();C=comb(D,runs,ns);ev=np.linalg.eigvalsh(C)
    dim=len(C)
    print(D,runs,'lam_min=%.4f  >= Pr G=%.4f ; crude 1-4q^2/D=%.3f; nonadaptive entangled T=%.4f <= %.4f'%(ev[0],pG(D,runs),1-4*sum(runs)**2/D,abs(ev-1).sum()/2/dim,1-pG(D,runs)),'%.1fs'%(time.time()-t),flush=True)
