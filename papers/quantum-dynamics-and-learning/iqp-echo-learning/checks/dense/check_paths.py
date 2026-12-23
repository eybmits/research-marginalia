"""Independent test of the orthogonal path identity.

Directly evolves density matrices in the computational basis with Pauli
channels interleaved after rotations in arbitrary order. A separate enumerator
uses closed Walsh paths. The two calculations share only gate/fault lists.
"""
from itertools import product
import math
import numpy as np

def setup(m,model):
    gates=[1<<i for i in range(m)]
    edges=[(1<<i)|(1<<j) for i in range(m) for j in range(i+1,m)]
    gates=gates+edges
    if model=='mixed':
        rng=np.random.default_rng(m+1375);rng.shuffle(gates)
    channels=[]
    for j,s in enumerate(gates):
        sub=[i for i in range(1<<m) if i&s==i]
        if model=='mixed':
            # Strings encoded by P=X^c Z^b up to global phase.
            a=s&-s;B=s^a
            ch=[(a,s,.018*(j+1)), (s,B,.027), (0,a,.041), (s,s,.015)]
        elif model=='depolarizing' and s.bit_count()==2:
            prob=.5*math.log(m)/len(edges)
            ch=[(c,b,prob/15) for c in sub for b in sub if c|b]
        else:
            ch=[]
        channels.append(ch)
    readout=.035 if model=='mixed' else 0.
    return gates,channels,readout

def xor_z(x):return (-1)**int(x).bit_count()

def matrix_test(m,gates,channels,readout,chunk=4096):
    n=1<<m;M=8**len(gates);outputs=np.arange(n)
    H=np.array([[xor_z(x&y) for x in outputs] for y in outputs])
    rotations=np.exp(1j*math.pi/8*np.arange(8)[:,None,None]*H[None,:,:])
    a=(1-readout)**m * math.prod(1-sum(w for _,_,w in ch) for ch in channels)
    totals=np.zeros(4)
    for start in range(0,M,chunk):
        codes=np.arange(start,min(start+chunk,M))
        psi=np.ones((len(codes),n),complex)/np.sqrt(n)
        rho=np.ones((len(codes),n,n),complex)/n
        for g,ch in zip(gates,channels):
            rot=rotations[codes%8,g,:];codes//=8
            psi*=rot
            rho*=rot[:,:,None]*rot[:,None,:].conj()
            out=rho*(1.-sum(w for _,_,w in ch))
            for c,b,w in ch:
                idx=outputs^c
                phased=rho*(H[b,:,None]*H[b,None,:])
                out+=w*phased[:,idx[:,None],idx[None,:]]
            rho=out
        t=np.abs(psi@H)**2
        noisy=np.sum((rho@H)*H,axis=1).real
        for j in range(m):
            noisy=(1-readout)*noisy+readout*noisy[:,outputs^(1<<j)]
        assert np.min(noisy)>=-1e-10
        assert np.max(abs(noisy.mean(axis=1)-1))<2e-12
        W=t-1;V=(noisy-1)/a
        totals+=np.array([(W*W).sum(),(V*W).sum(),(V*V).sum(),((V-W)**2).sum()])
    return totals/(M*n)
def path_test(m,gates,channels,readout):
    n=1<<m
    a=(1-readout)**m * math.prod(1-sum(w for _,_,w in ch) for ch in channels)
    stats=np.zeros(4)
    for u in range(1,n):
        active=[s for s in gates if xor_z(s&u)==-1]
        closed=[]
        for toggles in product([0,1],repeat=len(active)):
            actions={s*bit for s,bit in zip(active,toggles)}
            weight=(1-2*readout)**u.bit_count()
            z=0
            for g,ch in reversed(list(zip(gates,channels))):
                weight*=1-sum(2*w for c,b,w in ch if xor_z(u&b)*xor_z(z&c)==-1)
                if g in actions:z^=g
            if z==0:closed.append(weight/a)
        assert len(closed)==2**(len(active)-m)
        r=np.array(closed)
        stats+=np.array([1.,r.mean(),(r*r).mean(),((r-1)**2).mean()])/n
    return stats

if __name__=="__main__":
    for m in [2,3]:
        for model in ['mixed','depolarizing']:
            data=setup(m,model)
            M=8**len(data[0])
            p=path_test(m,*data);d=matrix_test(m,*data)
            assert np.allclose(p,d,atol=2e-12,rtol=0)
            print(f'm={m} {M:,} angle programs, {model} noise')
            print('  ideal variance, scaled cross moment, scaled variance, scaled squared residual')
            print('  path      ',*map(lambda x:f'{x:.12g}',p))
            print('  density   ',*map(lambda x:f'{x:.12g}',d))
            print(f'  max error {np.max(abs(p-d)):.3g}')
