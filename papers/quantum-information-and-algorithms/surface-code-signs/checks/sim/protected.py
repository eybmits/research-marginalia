"""Physical X frame chosen before the coherent idle. Run the same frame at the end."""
from surface import Surface
from math import comb
import sys
import numpy as np

def sign(q):
    x,y=q
    return -1 if (x+1)*y%2 else 1

def frame(S):
    return {s:int(np.prod([sign(q) for q in s])) for s in S.raw}

def emit(d,r,t,spread=0.,seed=111):
    S=Surface(d)
    f=2*r*t
    rng=np.random.default_rng(seed)
    signs=frame(S)
    angles={s:(f if len(s)==1 else t)*signs[s]*(1+spread*rng.uniform(-1,1)) for s in S.raw}
    phys=[(m,angles[s]) for s,m in S.raw.items() if m]
    eff=[(m,sum(angles[s] for s in supp)) for m,supp in S.groups.items()]
    eff=[(m,a) for m,a in eff if a]
    label=f"{d},{r},{t}" if not spread else f"{d},{r},{t},{spread},{seed}"
    print(label,S.n+1,len(phys),len(eff))
    for m,a in phys+eff: print(m,a)

def verify():
    for d in [3,5,7,9,11,15,21,31]:
        S=Surface(d)
        eff=S.effective(1.,1.,frame(S))
        assert all(abs(eff[m])==2-len(s) for m,s in S.groups.items())
        active_pairs=[m for m,s in S.groups.items() if len(s[0])==2 and eff[m]]
        assert len(active_pairs)==d-1
        for m in active_pairs:
            assert all(y in (None,-1,d-1) for x,y in S.vertices(m))
        print("distance",d,"physical Z,ZZ",d*d,2*d*(d-1),"surviving labels",sum(bool(v) for v in eff.values()),"surviving pairs",len(active_pairs))
        if d<=5:
            for t in [.006,.04,.08,.15]:
                for f in [0,.7*t,t,1.5*t]:
                    out=[]
                    for signs in [None,frame(S)]:
                        p=np.abs(S.full(f,t,signs=signs))**2
                        out.append(np.minimum(p[0],p[1]).sum())
                    print("  ",f,t,*out, out[0]/out[1] if out[1] else float('nan'))

if __name__=="__main__":
    if len(sys.argv)==1:verify()
    else:
        for arg in sys.argv[1:]:
            a=arg.split(",")
            emit(int(a[0]),float(a[1]),float(a[2]),*([float(a[3]),int(a[4])] if len(a)>3 else []))

