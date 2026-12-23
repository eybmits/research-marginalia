"""Independent strip evaluation on a physical patch, by variable elimination.
No cell rules, no translational invariance and no transfer-matrix indexing.
A double phase graph is generated from every physical qubit and NN pulse.
"""
from itertools import product
import numpy as np
from transfer import moments
from endcap import moment_cap

def variables(d,phi,theta,y=4):
    assert d>=3 and d%2==1
    k=(d+1)//4
    left=(-1,0);right=(d-1,0)
    centers={(4*j,y) for j in range(k)}
    guards={(x+dx,y+dy) for x,y in centers
            for dx,dy in [(0,2),(0,-2),(1,1),(1,-1),(-1,1),(-1,-1)] if 0<=x+dx<=d-2}
    if d%4==1:
        guards={v for v in guards if v[0]<4*(k-1)-1}
        centers.add((4*k-2,y+2))
    projected=centers|guards
    faces=[(x,z) for x in range(d-1) for z in range(-1,d) if (x+z)%2==0]
    masks={}
    for i,j in product(range(d),repeat=2):
        f={v for v in faces if i-v[0] in [0,1] and j-v[1] in [0,1]}
        if i==0:f.add(left)
        if i==d-1:f.add(right)
        assert len(f)==2
        masks[i,j]=f
    edges={}
    for pos,f in masks.items():
        i,j=pos
        for g,angle in [(f,phi)]+[(f^masks[nn],theta) for nn in [(i+1,j),(i,j+1)] if nn in masks]:
            if not (projected&g):continue
            u,v=sorted(g)
            for copy in [0,1]:
                a=(u,copy if u in projected else 0)
                b=(v,copy if v in projected else 0)
                edges[a,b]=edges.get((a,b),0.)+(-1)**copy*angle
    return edges,centers,left,right

def evaluate(d,phi,theta,signed=False,y=4):
    edges,c,l,r=variables(d,phi,theta,y)
    g={}
    z=np.array([1.,-1.])
    factors=[]
    for (i,j),angle in edges.items():
        g.setdefault(i,set()).add(j);g.setdefault(j,set()).add(i)
        factors.append(((i,j),np.exp(1j*angle*np.outer(z,z))))
    for v in g:
        marked=v[0] in c or (signed and v[0] in [l,r])
        factors.append(((v,),z if marked else np.ones(2)))
    width=0
    while g:
        def score(v):
            a=g[v]
            return len(a),sum(len(a-g[w]) for w in a),v
        u=min(g,key=score)
        nbr=g.pop(u)
        width=max(width,len(nbr))
        assert width<22
        for a in nbr:g[a]=(g[a]|nbr)-{u,a}
        old=[f for f in factors if u in f[0]]
        factors=[f for f in factors if u not in f[0]]
        group=tuple(sorted(nbr|{u}))
        h=1.
        for members,tensor in old:
            assert list(members)==sorted(members)
            h=h*tensor.reshape([2 if q in members else 1 for q in group])
        factors.append((tuple(sorted(nbr)),h.mean(axis=group.index(u))))
    assert all(not f[0] for f in factors)
    return np.prod([q[1] for q in factors]),width

if __name__=="__main__":
    for d in range(11,30,2):
        for p,t in [(.028,.04),(.08,.04),(.017,.13)]:
            k=(d+1)//4
            a,w=evaluate(d,p,t)
            b,z=evaluate(d,p,t,True)
            u,v=(moments if d%4==3 else moment_cap)(k,t,p/t)
            rel=max(abs(a-u),abs(b-v))/u
            print(f"d={d} phi={p} theta={t} width={max(w,z)} p={u:.10g} corr={v/u:.9g} relative {rel:.3g}",flush=True)
            assert rel<1e-10

