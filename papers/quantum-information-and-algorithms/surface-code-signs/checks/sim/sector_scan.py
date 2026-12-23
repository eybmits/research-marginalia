"""Enumerate every inequivalent static X frame on patches of distances 3 and 5.

Physical sign strings modulo X-checks and X_L correspond to Z-stabilizer
eigenvalues. Replacing a sign string by a coset equivalent one can only
multiply each syndrome/logical-class amplitude by a phase.
"""
import numpy as np
from surface import Surface
from protected import frame, sign
import csv

def sector_index(s):
    d=s.d
    z=[(x,y) for x in range(-1,d) for y in range(d-1) if (x+y)%2==1]
    cols=[sum(1<<j for j,(u,v) in enumerate(z) if 0<=x-u<=1 and 0<=y-v<=1) for x,y in s.q]
    basis={0:0}
    for i,c in enumerate(cols):
        if c in basis:continue
        basis.update({v^c:w|(1<<i) for v,w in basis.items()})
    assert len(basis)==1<<s.n
    protected=0
    for q,c in zip(s.q,cols):
        if sign(q)<0:protected^=c
    assert protected==s.L-1
    return np.array([basis[i] for i in range(len(basis))])

def fwht(a):
    rows,n=a.shape
    w=1
    while w<n:
        m=a.reshape(rows,-1,2*w)
        diff=m[:,:,:w]-m[:,:,w:]
        m[:,:,:w]+=m[:,:,w:]
        m[:,:,w:]=diff
        w*=2
    return a

def scan(s,angles):
    n=2*s.L
    m=sector_index(s)
    q={v:i for i,v in enumerate(s.q)}
    scores=[]
    for i in range(0,len(m),32):
        z=1-2*((m[i:i+32,None]>>np.arange(s.d**2))&1)
        p=np.zeros((len(z),n)); t=np.zeros_like(p)
        for mask,supp in s.groups.items():
            for e in supp:
                value=z[:,q[e[0]]]
                if len(e)==1:p[:,mask]+=value
                else:t[:,mask]+=value*z[:,q[e[1]]]
        fwht(p);fwht(t)
        scores.append([])
        for a,b in angles:
            amp=fwht(np.exp(1j*(a*p+b*t))/n)
            prob=abs(amp)**2
            assert np.max(abs(prob.sum(axis=1)-1))<2e-13
            scores[-1].append(np.minimum(prob[:,:s.L],prob[:,s.L:]).sum(axis=1))
    arr=np.hstack(scores)
    for (a,b),vals in zip(angles,arr):
        for j,flips in [(0,None),(-1,frame(s))]:
            ref=np.min(abs(s.full(a,b,signs=flips))**2,axis=0).sum()
            assert abs(vals[j]-ref)<1e-12
        tol=1e-10*vals[-1]+1e-19
        yield [s.d,a,b,len(m),vals[0],vals[-1],vals.min(),np.median(vals),vals.max(),
               np.count_nonzero(vals<vals[-1]-tol),np.count_nonzero(abs(vals-vals[-1])<=tol),np.argmin(vals)]

if __name__=="__main__":
    settings=[(.028,.04),(.04,.04),(.05,.01),(.04,0.),(.08,.08),(.20,.20),(.35,.25)]
    with open("results/sectors.csv","w") as out:
        w=csv.writer(out)
        w.writerow("d,phi,theta,sectors,ordinary,protected,best,median,worst,strictly_better,ties,best_id".split(","))
        for d in (3,5):
            for row in scan(Surface(d),settings):
                w.writerow(row);out.flush()
                print(*row,flush=True)
