"""Check of the rank-at-a-cut formula (paper: Proposition 25, Eq. (13)):
    dim I_{xy} = nu(I_x + K_y),   nu(V) = (dim V + dim(V cap V^perp))/2,
for random Lagrangian relations (random stabilizer reservoir steps) and random words x, y.
I_x = R_x(0) is computed by applying the relations of x to the zero subspace; K_y = {h : (h,0) in R_y} is computed as
R_y^T(0), where R_y^T applies the transposed relations of y in reverse order."""
import random, sys
from relations import Space, rref, mkform
def transpose(sp,R):
    return tuple(((r&sp.full)<<sp.w)|(r>>sp.w) for r in R)
def rank(vs):
    return len(rref(list(vs)))
def nu(sp,V):
    V=list(rref(list(V))); d=len(V)
    if d==0: return 0
    f=sp.f
    # dim(V cap V^perp) = d - rank of the Gram matrix of V
    rows=[sum(f(a,b)<<j for j,b in enumerate(V)) for a in V]
    return (d+(d-rank(rows)))//2
def run(u,k,trials,seed=1):
    random.seed(seed); sp=Space(u); fails=0; checked=0
    for _ in range(trials):
        Rs=[sp.rand_relation() for _ in range(k)]
        x=[random.randrange(k) for _ in range(random.randint(1,2*u+2))]
        y=[random.randrange(k) for _ in range(random.randint(1,2*u+2))]
        Ix=()
        for a in x: Ix=sp.apply(Rs[a],Ix)
        Ixy=Ix
        for a in y: Ixy=sp.apply(Rs[a],Ixy)
        Ky=()
        for a in reversed(y): Ky=sp.apply(transpose(sp,Rs[a]),Ky)
        lhs=len(Ixy); rhs=nu(sp,list(Ix)+list(Ky)); checked+=1
        if lhs!=rhs: fails+=1
    return checked,fails
if __name__=="__main__":
    total=0; bad=0
    for u,k in ((2,2),(3,2),(3,3),(4,2),(4,3),(5,2)):
        c,f=run(u,k,int(sys.argv[1]) if len(sys.argv)>1 else 200,seed=u*10+k)
        total+=c; bad+=f; print(f"u={u} k={k}: {c} random cuts, {f} failures",flush=True)
    print(f"total: {total} cuts, {bad} failures")
