"""Shared helpers for the searches over stabilizer reservoirs: the shift-register (delay-line) seed, a random
transvection as mutation, a random Lagrangian relation, the radius of a reservoir, and a record keeper that saves
the reservoirs attaining the largest values to records/<script>_u<u>_k<k>_s<seed>.json."""
import random, json, os, collections
from relations import rref
sp=None; u=None; W=None
def init(space,uu):
    global sp,u,W; sp=space; u=uu; W=2*uu
def pauli(q,a): return (1<<q) if a==0 else ((1<<(u+q)) if a==1 else (1<<q)|(1<<(u+q)))
def shift(h):
    z=h&((1<<u)-1); x=h>>u; rot=lambda v: ((v<<1)|(v>>(u-1)))&((1<<u)-1)
    return rot(z)|(rot(x)<<u)
def rel_measure_then(G,Kq):
    """relation: measure the single Pauli Kq, then apply the symplectic map G"""
    gens=[Kq, G(Kq)<<W]; basis=[]
    for v in [1<<i for i in range(W)]:
        if sp.f(v,Kq)==0: basis.append(v)
    gens+=[e|(G(e)<<W) for e in basis if e!=Kq][:W-2]
    R=rref(gens); assert len(R)==W; return R
def seed_shift(a,k): return rel_measure_then(shift,pauli(u-1,a%3))
def mutate(R):
    t=random.randrange(1,1<<(2*W)); return tuple(g^t if sp.frel(g,t) else g for g in R)
def randrel():
    R=tuple((1<<i)|((1<<i)<<W) for i in range(W))
    for _ in range(6*W): R=mutate(R)
    return R
def radius(Rs):
    """largest number of letters needed to reach a pure sign-free state from the maximally mixed state"""
    dist={():0}; q=collections.deque([()])
    while q:
        H=q.popleft()
        for R in Rs:
            T=sp.apply(R,H)
            if T not in dist: dist[T]=dist[H]+1; q.append(T)
    return max(v for H,v in dist.items() if len(H)==u)
class Records:
    """For each criterion, keeps the first reservoir found that attains the largest value."""
    def __init__(self,script,uu,k,seed,budget,keys):
        self.path=os.path.join(os.path.dirname(os.path.abspath(__file__)),'records',f'{script}_u{uu}_k{k}_s{seed}.json')
        self.meta=dict(script=script,u=uu,k=k,seed=seed,candidates=budget); self.keys=keys; self.best={}
    def update(self,cand,**vals):
        changed=False
        for key in self.keys:
            if vals[key] is not None and (key not in self.best or vals[key]>self.best[key][key]):
                self.best[key]=dict(vals,rels=[list(r) for r in cand]); changed=True
        return changed
    def save(self,extra=None,final=False):
        """final=True marks the file written after the whole budget was searched; earlier saves are partial."""
        os.makedirs(os.path.dirname(self.path),exist_ok=True)
        out=dict(self.meta); out['complete']=final; out.update(extra or {}); out['records']=self.best
        with open(self.path,'w') as fh: json.dump(out,fh)
