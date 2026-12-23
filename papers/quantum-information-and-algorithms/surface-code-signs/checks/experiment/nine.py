"""Six destructive-readout tests of a 9-data-qubit rotated memory.

No hardware or network calls. Exports OpenQASM 2 and evaluates the exported
gate list by an independent complex state-vector calculation. Counts mode
expects one JSON object with shot counts on the six circuits. Read README.
"""
from pathlib import Path
import math
import json
import re
import sys
import argparse
import numpy as np
from scipy.stats import beta

HERE=Path(__file__).resolve().parent
SETTINGS=("ordinary_0_X","ordinary_1_X","protected_plus_X","protected_minus_X","protected_0_Z","protected_1_Z")
EX=((0,1,3,4),(2,5),(3,6),(4,5,7,8))
BASE=((4,3),(4,5),(0,1),(8,7),(0,3),(8,5),(1,4),(7,4),(2,5),(6,3))
F=(1,7)
N=512
inds=np.arange(N)
# Big-endian strings, c[0] is the least significant bit.
def flip(q):return 1<<(3*q[0]+q[1])
def rot(v):
    x,y=divmod(v,3)
    return 3*(2-y)+x

def generate(label,phi=.12,theta=.12):
    pattern,prep,basis=label.split("_")
    code=['OPENQASM 2.0;','include "qelib1.inc";','qreg q[9];','creg c[9];']
    def one(name,q):code.append(f"{name} q[{q}];")
    def pair(i,j):
        assert abs(i//3-j//3)+abs(i%3-j%3)==1
        code.append(f"cx q[{i}],q[{j}];")
    if prep in ("1","minus"):one("x",4)
    if prep in ("plus","minus"):one("h",4)
    for i in [0,2,6,8]:one("h",i)
    for i,j in BASE:pair(i,j)
    def frame():
        code.append("barrier q;")
        if pattern=="protected":
            for i in F:one("x",i)
        code.append("barrier q;")
    frame()
    for i in range(9):one(f"rz({-2*phi:.16g})",i)
    # A native ZZ drift is preferable to the CX-RZ-CX decomposition.
    for step in (1,3):
        for offset in (0,1):
            for i in range(9):
                if (i//step)%3==offset:
                    j=i+step
                    pair(i,j);one(f"rz({-2*theta:.16g})",j);pair(i,j)
    frame()
    if basis=="X":
        for i in range(9):one("h",i)
    code.append("measure q -> c;")
    return "\n".join(code)+"\n"

def exact(code):
    """Simulate the exported QASM subset literally, not a reduced code model."""
    psi=np.zeros(N,complex);psi[0]=1.
    for line in code.splitlines()[4:]:
        if line.startswith(("barrier ","measure ")):continue
        op=line.split()[0];i,*j=map(int,re.findall(r'q\[(\d+)\]',line))
        if op=="x":psi=psi[inds^(1<<i)]
        elif op=="cx":psi=psi[inds^(((inds>>i)&1)<<j[0])]
        elif op=="h":
            psi=(psi[inds^(1<<i)]+(1-2*((inds>>i)&1))*psi)/np.sqrt(2.)
        elif op.startswith("rz("):
            alpha=float(op[3:-1])
            psi*=np.exp(-.5j*alpha*(1-2*((inds>>i)&1)))
        else:raise ValueError(line)
    assert abs(np.linalg.norm(psi)-1)<1e-12
    return abs(psi)**2

def odd(sub):
    return sum((inds>>q)&1 for q in sub)%2

def marker(label):
    pattern,prep,basis=label.split("_")
    if pattern=="ordinary":return odd([0,1,2,6,7,8]).astype(bool)
    perm=lambda i:i if basis=="X" else rot(i)
    syndrome=sum((1<<j)*odd([perm(i) for i in e]) for j,e in enumerate(EX))
    change=np.isin(syndrome,[1,2,6,7,11])
    raw=odd([perm(i) for i in range(3)])
    return (raw^change^int(prep in ("1","minus"))).astype(bool)

def rates(phi,theta,readout):
    obs=[]
    for lab in SETTINGS:
        p=exact(generate(lab,phi,theta))
        for i in range(9):p=p*(1-readout)+readout*p[inds^(1<<i)]
        obs.append(float(p[marker(lab)].sum()))
    # Check parity flag formula for either logical preparation and readout.
    for sign,value in zip([1,-1],obs[:2]):
        w=phi+sign*theta
        mu=(np.cos(4*w)*np.cos(2*w))**2
        assert abs(value-.5*(1-mu*(1-2*readout)**6))<1e-12
    return np.array(obs)

def lb(x,y):
    # Input p0 lower bound and p1 upper bound; if no ordering, cannot certify.
    return .25*((np.sqrt(x)-np.sqrt(y))**2+
                (np.sqrt(1-x)-np.sqrt(1-y))**2)*(x>y)

def compare(a):
    x,y,*others=a
    return lb(x,y),sum(others)/2.

def bands(count,n,alpha=.01):
    """Simultaneous one-sided Clopper-Pearson bounds plus a union bound."""
    z=alpha/6
    m=np.asarray(count)
    Nobs=np.asarray(n)
    out=np.ones_like(m,dtype=float)
    out[0]=np.where(m[0]==0,0.,beta.ppf(z,np.maximum(m[0],1),Nobs[0]-m[0]+1))
    out[1:]=np.where(m[1:]==Nobs[1:],1.,
             beta.isf(z,m[1:]+1,np.maximum(Nobs[1:]-m[1:],1)))
    return compare(out)

def evaluate(counts):
    n=[];m=[]
    if set(counts)!=set(SETTINGS):raise ValueError("Check six setting labels")
    for lab in SETTINGS:
        flag=marker(lab)
        c=counts[lab]
        if not c or not all(re.fullmatch(r"[01]{9}",k) and type(z)==int and z>=0 for k,z in c.items()):
            raise ValueError("Expect 9-bit c8...c0 keys and nonnegative integer counts")
        x=sum(c.values())
        if not x:raise ValueError("Zero total shots")
        n.append(x);m.append(sum(int(flag[int(k,2)])*z for k,z in c.items()))
        print(lab,m[-1],"/",n[-1])
    lo,hi=bands(m,n)
    print(f"99% joint one-sided bounds, ordinary >= {lo:.8f}, protected <= {hi:.8f}")
    print("Strict comparison certified under protocol assumptions" if lo>hi else "Inconclusive")

def power(path,simulations=20000):
    import csv
    rng=np.random.default_rng(774367)
    with path.open('w') as stream:
        writer=csv.writer(stream)
        writer.writerow(['phi','theta','readout','shots_per_setting','trials',*SETTINGS,
                         'ordinary_floor','protected_ceiling','fraction_certified'])
        for f,t in [(.028,.04),(.04,.04),(.08,.08),(.10,.10),(.12,.12),(.14,.14)]:
            for q in [0.,.001,.005,.01,.015,.02]:
                p=rates(f,t,q);lo,hi=compare(p)
                for n in [2000,5000,10000,20000,50000]:
                    freq=rng.binomial(n,p[:,None],size=(6,simulations))
                    # Memoize endpoints for repeated event counts.
                    a,inv=np.unique(freq,return_inverse=True)
                    z=.01/6
                    lower=np.where(a==0,0.,beta.ppf(z,np.maximum(a,1),n-a+1))
                    upper=np.where(a==n,1.,beta.isf(z,a+1,np.maximum(n-a,1)))
                    inv=inv.reshape(freq.shape)
                    l=lb(lower[inv[0]],upper[inv[1]])
                    h=upper[inv[2:]].sum(axis=0)/2.
                    if n==2000:
                        l2,h2=bands(freq[:,:10],np.full((6,10),n))
                        assert np.allclose(l[:10],l2) and np.allclose(h[:10],h2)
                    result=float(np.mean(l>h))
                    writer.writerow([f,t,q,n,simulations,*p,lo,hi,result])
                    if f==.12 and q in (0,.005,.01,.015) and n in (5000,20000,50000):
                        print(f"phi=theta={t} q={q:g} n={n:5d} L={lo:.6f} U={hi:.6f} power={result:.5f}")

def export():
    dest=HERE/"qasm"
    dest.mkdir(exist_ok=True)
    for lab in SETTINGS:
        path=dest/(lab+".qasm")
        path.write_text(generate(lab))
        p=exact(path.read_text())
        print(lab,round(float(p[marker(lab)].sum()),8))
    # Exercise analysis on explicitly synthetic, independently sampled counts.
    rng=np.random.default_rng(2772);obs={}
    for lab in SETTINGS:
        p=exact(generate(lab))
        for i in range(9):p=.99*p+.01*p[inds^(1<<i)]
        shot=rng.multinomial(50000,p/p.sum())
        obs[lab]={format(i,"09b"):int(c) for i,c in enumerate(shot) if c}
    (HERE/"synthetic_counts.json").write_text(json.dumps(obs,indent=2,sort_keys=True)+"\n")
    print("Synthetic validation only, independent 1% readout flips")
    evaluate(obs)

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--counts",type=Path)
    parser.add_argument("--power",type=Path)
    parser.add_argument("--export",action="store_true")
    args=parser.parse_args()
    if args.counts:evaluate(json.loads(args.counts.read_text()))
    elif args.export:export()
    elif args.power:power(args.power)
    else:
        for lab in SETTINGS:
            z=exact((HERE/"qasm"/(lab+".qasm")).read_text())
            assert np.max(abs(z-exact(generate(lab))))<1.e-13
        print("Verified exported circuits at all six settings.")
        for q in [0.,.005,.01,.02]:
            p=rates(.12,.12,q)
            print("Readout rate",q,"events",p,"bounds",compare(p))

