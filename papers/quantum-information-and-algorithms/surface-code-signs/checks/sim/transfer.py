"""Exact finite transfer for a repeated event in one strip of a rotated surface code.
For d=4k-1, k>=3 take the centers at (4j,4). The event demands X=-1 there,
X=+1 at their off-axis neighbors, and leaves all other outcomes unspecified.
All matrices divide out theta^2 per cell. States on a cut have 3 external
spins and two independent copies of two right-hand guard spins (dimension 128).
"""
from itertools import product
from functools import lru_cache
import numpy as np
from surface import Surface

def configs(n):
    return 1-2*((np.arange(1<<n)[:,None]>>np.arange(n))&1)

def geom(which):
    d=19
    s=Surface(d)
    x={'left':0,'bulk':8,'right':16}[which]
    y=8
    O=(x,y)
    l,r=(-1,None),(d-1,None)
    a=[l] if which=='left' else [(x-2,y+t) for t in (0,-2,2)]
    b=[r] if which=='right' else [(x+2,y+t) for t in (0,-2,2)]
    p=[] if which=='left' else [(x-3,y+t) for t in (-1,1)]
    L=[] if which=='left' else [(x-1,y+t) for t in (-1,1)]
    U=[(x,y+t) for t in (-2,2)]
    R=[(x+1,y+t) for t in (-1,1)]
    guards=L+U+R
    skip=[] if which=='right' else [(x+3,y+t) for t in (-1,1)]
    e=[]
    edges={}
    for m in s.groups:
        i,j=s.vertices(m)
        if not ({i,j}&set(guards+[O])) or i in skip or j in skip:continue
        for v in (i,j):
            if v not in [O]+guards+a+b+p+e:e.append(v)
        edges[i,j]=(len(s.groups[m]),len(s.groups[m][0])==1)
    assert len(e)==(4 if which=="left" else 6)
    return O,a,b,p,guards,e,edges

@lru_cache(maxsize=3)
def ingredients(which):
    O,a,b,p,guards,e,edges=geom(which)
    # axis order a,b,guards,exterior,prior right guards
    groups=[a,b,guards,e,p]
    sizes=tuple(2**len(v) for v in groups)
    spins={}
    for j,g in enumerate(groups):
        shape=[1]*5;shape[j]=2**len(g)
        for key,z in zip(g,configs(len(g)).T):
            spins[key]=z.reshape(shape).astype(np.int16)
    H=np.zeros((2,)+sizes[:3]+(1,1),dtype=np.int16)
    E=np.zeros((2,)+sizes,dtype=np.int16)
    for (i,j),(n,single) in edges.items():
        w=int(single)
        if O in [i,j]:
            H[w]+=n*spins[i if j==O else j]
        else:
            E[w]+=n*spins[i]*spins[j]
    return H,E

def cell(which,t,ratio=.7):
    H,E=ingredients(which)
    h=H[0]+ratio*H[1]
    ec=E[0]+ratio*E[1]
    A=(h if t==0 else np.sin(h*t)/t)*np.exp(1j*t*ec)
    A=A.transpose(0,1,3,4,2) # a,b,e,p,g
    na,nb,ne,npast,ng=A.shape
    nr=1 if which=='right' else 4
    A=A.reshape(na,nb,ne,npast,nr,ng//nr).sum(axis=-1)/ng
    T=np.einsum("abepu,abeqv->apqbuv",A,A.conj(),optimize=True)/(ne*nb)
    return T.reshape(na*npast**2,nb*nr**2)

def strip(t,ratio=.7):
    L=cell('left',t,ratio)
    R=cell('right',t,ratio)
    T=cell('bulk',t,ratio)
    left=np.stack([(L[0]+L[1])/2,(L[0]-L[1])/2])
    right=np.stack([R[:,0]+R[:,1],R[:,0]-R[:,1]])
    return left,T,right

def moments(k,t,ratio=.7):
    L,T,R=strip(t,ratio)
    v=(L@np.linalg.matrix_power(T,k-2)*R).sum(axis=1)
    assert max(abs(v.imag))<1e-10*abs(v[0])
    return v.real*t**(2*k)

def sectors(t,ratio=.7):
    # simultaneous global Z reversal sends index i -> 127-i
    L,T,R=strip(t,ratio)
    assert np.max(abs(T-T[::-1,::-1]))<1e-12
    d=len(T)//2
    for j in [0,1]:
        s=(-1)**j
        assert np.max(abs(L[j]-s*L[j,::-1]))<1.e-12
        assert np.max(abs(R[j]-s*R[j,::-1]))<1.e-12
        yield 2*L[j,:d],T[:d,:d]+s*T[:d,:d-1:-1],R[j,:d]

def spec(t,ratio=.7):
    vals=[]
    for l,a,r in sectors(t,ratio):
        w,v=np.linalg.eig(a)
        order=np.argsort(-abs(w))
        w=w[order];v=v[:,order]
        amp=(l@v[:,0])*np.linalg.solve(v,r)[0]
        vals.append((float(w[0].real),float(abs(w[1])),float(amp.real)))
    return vals

def tilt(t,ratio,z,h):
    horiz=np.sin(2*t)*(z*z+1/z**2)
    diag=np.sin(2*ratio*t)*(z+1/z)
    return max(horiz+diag*h,diag*(1+1/h),2*diag)

def bestz(t,ratio):
    lo=1.;hi=np.sqrt(1/np.sin(2*t))
    h=0.
    for _ in range(70):
        z=.5*(lo+hi);g=np.sin(2*ratio*t)*(z+1/z)
        h=g/(1-g) if g<.5 else 1.
        if tilt(t,ratio,z,h)<=1.+1e-14:lo=z
        else:hi=z
    return lo

def demo():
    for t in [0.,.005,.01,.02,.03,.04,.05,.06,.08,.10]:
        ratio=.7
        a,b=spec(t,ratio)
        K=b[0]**2/a[0]
        protected=4 if t==0 else bestz(t,ratio)**(-4)/t**2
        print(f"t={t:.3f} lambda+ {a[0]:.7f} lambda- {b[0]:.7f} sub {max(a[1],b[1]):.6f} amp {a[2]:.6f},{b[2]:.6f} lower {K:.7f} upper {protected:.7f} ratio {K/protected:.4f}")
    for k in [3,4,5,10,20]:
        p,g=moments(k,.04,.7)
        print(f"d={4*k-1}, event {p:.7g}, signed {g:.7g}, lower {g*g/(4*p):.7g}")

if __name__=="__main__":demo()
