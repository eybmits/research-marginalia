"""Physical rotated-code incidence, circuits and small reference laws.

Data qubit (x,y) has integer label x*d+y. Check (x,y) is the square with
that lower left corner, intersected with [0,d-1]^2. Bits increase from the
least significant end. The final bit tracks commutation with logical X on x=0.
"""
import math
from collections import defaultdict, Counter
from itertools import product
import numpy as np


class Surface:
    def __init__(self,d):
        assert d>=3 and d%2==1
        self.d=d
        self.q=list(product(range(d),repeat=2))
        self.faces=[(x,y) for x in range(d-1) for y in range(-1,d) if (x+y)%2==0]
        self.index={f:i for i,f in enumerate(self.faces)}
        self.n=len(self.faces)
        assert self.n==(d*d-1)//2
        self.L=1<<self.n
        self.checks={f:tuple((f[0]+u,f[1]+v) for u,v in product((0,1),repeat=2)
                            if 0<=f[1]+v<d) for f in self.faces}
        self.bits={(x,y):int(x==0)*self.L for x,y in self.q}
        for f,sites in self.checks.items():
            for q in sites:
                self.bits[q]|=1<<self.index[f]
        self.singles={(q,):self.bits[q] for q in self.q}
        self.pairs={(q,t):self.bits[q]^self.bits[t] for q in self.q
                    for t in ((q[0]+1,q[1]),(q[0],q[1]+1)) if t in self.bits}
        self.raw={**self.singles,**self.pairs}
        self.groups=defaultdict(list)
        for support,mask in self.raw.items():
            if mask:
                self.groups[mask].append(support)
        self.check_geometry()

    def vertices(self,mask):
        f=[self.faces[i] for i in range(self.n) if mask&(1<<i)]
        if mask&self.L:
            f.insert(0,(-1,None))
        if mask and len(f)==1:
            f.append((self.d-1,None))
        return f

    def check_geometry(self):
        for mask,supports in self.groups.items():
            assert 0<len(supports)<=2
            assert len({len(q) for q in supports})==1
            (x,y),(a,b)=self.vertices(mask)
            k=len(supports[0])
            assert (a-x)==1 if k==1 else (a-x) in (0,2)
            if None not in [y,b]:
                assert abs(x-a)+abs(y-b)==2
                assert len(supports)==(1 if k==1 else
                    (2 if a==x or y not in (-1,self.d-1) else 1))
            else:
                J=b if y is None else y
                assert len(supports)==(1 if J in (-1,self.d-1) else 2)

    def effective(self,phi,theta,signs=None):
        def ang(support):
            return (phi if len(support)==1 else theta)*(1 if signs is None else signs.get(support,1))
        return {mask:sum(map(ang,s)) for mask,s in self.groups.items()}

    def fields_edges(self,phi,theta,logical=0,signs=None):
        fields=np.zeros(self.n)
        edges={}
        for mask,a in self.effective(phi,theta,signs).items():
            if (mask&self.L) and logical:
                a=-a
            ends=tuple(i for i in range(self.n) if mask&(1<<i))
            if len(ends)==1: fields[ends[0]]+=a
            else:
                assert len(ends)==2
                edges[ends]=a
        return fields,edges

    def circuit(self,phi,theta,model="coherent",signs=None):
        if model=="raw":
            return [(m,np.sin(phi if len(s)==1 else theta)**2)
                    for s,m in self.raw.items() if m]
        eff=self.effective(phi,theta,signs)
        if model=="coherent":
            return list(eff.items())
        if model=="merged":
            return [(m,np.sin(a)**2) for m,a in eff.items()]
        if model=="root":
            return [(m,abs(np.tan(a))/(1+abs(np.tan(a)))) for m,a in eff.items()]
        if model=="rawroot":
            odds=abs(np.tan(np.array([phi,theta])))
            return [(m,odds[len(s)-1]/(1+odds[len(s)-1])) for s,m in self.raw.items() if m]
        raise KeyError(model)

    def full(self,phi,theta,model='coherent',signs=None):
        if self.d>5: raise ValueError('Use C++ backend or MPS at d>5.')
        if model=='coherent':
            a=np.zeros(2*self.L,dtype=complex)
        else:
            a=np.zeros(2*self.L)
        a[0]=1.
        labels=np.arange(a.size)
        for mask,q in self.circuit(phi,theta,model,signs):
            if model=="coherent":
                a=np.cos(q)*a+1j*np.sin(q)*a[labels^mask]
            else:
                a=(1-q)*a+q*a[labels^mask]
        return a.reshape(2,-1)

def risk(true,model):
    wrong=np.argmin(model,axis=0)
    return true[wrong,np.arange(true.shape[1])].sum()

if __name__=="__main__":
    for d in [3,5,7,9,11,15,19]:
        S=Surface(d)
        print(d,S.n,len(S.raw),len(S.groups),Counter((len(v[0]),len(v)) for v in S.groups.values()))
        if d<=5:
            for t in [.005,.03,.045,.06,.10]:
                true=abs(S.full(.8*t,t))**2
                print(f"theta={t:.3f} opt {risk(true,true):.8g}",end=' ')
                for model in ["raw","merged","root","rawroot"]:
                    q=S.full(.8*t,t,model)
                    print(f"{model} {risk(true,q)/risk(true,true):.6f}",end=' ')
                print()
