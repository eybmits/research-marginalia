"""Independent circuit, noise, collision and normalization checks.

Reads CSV output of batch.cpp. No phase-polynomial or Walsh transform is used
for the coherent state here. Each gate is applied in the measured basis.
"""
import numpy as np
from itertools import combinations
from pathlib import Path
import math,csv,sys
def masks(m):
    return [1<<i for i in range(m)]+[(1<<i)|(1<<j) for i,j in combinations(range(m),2)]

def row_data(record):
    m=int(record['m']); n=1<<m
    idx=np.arange(n)
    state=np.zeros(n,dtype=complex); state[0]=1
    twin=np.zeros(n);twin[0]=1.
    for mask,j in zip(masks(m),record['program'],strict=True):
        a=int(j)*math.pi/8
        state=math.cos(a)*state+1j*math.sin(a)*state[mask^idx]
        twin=math.cos(a)**2*twin+math.sin(a)**2*twin[mask^idx]
    p=abs(state)**2
    parity=np.array([(-1)**x.bit_count() for x in range(n)])
    bias=np.array([abs(p@parity[idx&s]) for s in range(1,n)])
    first=min([j.bit_count() for j in range(1,n) if bias[j-1]>1e-11] or [99])
    scores=dict(tv_twin=sum(abs(twin-p))/2,parity_max=max(bias),
                parity_1_2=max(bias[s-1] for s in masks(m)),first_weight=first,
                tv0=sum(abs(p-1/n))/2,chi2=np.mean((n*p-1)**2),
                mu3=np.mean((n*p)**3),mu4=np.mean((n*p)**4))
    return p,scores

def check_file(path):
    worst=0.
    records=0
    data={}
    for rec in csv.DictReader(open(path)):
        if int(rec['k'])!=max(2,int(rec['m'])//4): continue
        if int(rec['seed']) not in data: data[int(rec['seed'])]=row_data(rec)
        p,scores=data[int(rec['seed'])]
        n=len(p);m=int(rec['m']);idx=np.arange(n)
        if rec['noise']=='one_flip':
            a=sum(p[idx^(1<<i)] for i in range(m))/m
            c=1/m
        else:
            q=float(rec['q'])
            a=p.copy()
            for i in range(m): a=(1-q)*a+q*a[idx^(1<<i)]
            c=(q*q+(1-q)**2)**m
        noisy=dict(collision=c,tv_one=sum(abs(a-1/n))/2,chi2_noisy=np.mean((n*a-1)**2),
                   mu4_normalized=np.mean((n*a-1)**4)/c**2)
        for key,x in {**scores,**noisy}.items():
            diff=abs(x-float(rec[key]))
            assert diff<1e-10,(key,x,rec[key])
            worst=max(worst,diff)
        if int(rec['k'])==2:
            tv=np.maximum(0,1-n**2*np.outer(a,a)).mean()
            assert abs(float(rec['tv_batch'])-tv)<6*float(rec['mc_se'])+1e-10
        records+=1
    assert records>0
    print(f'{records} program-noise pairs verified by direct measured-basis simulation.')
    print(f'Maximum absolute deterministic statistic discrepancy {worst:.3g}.')

def combinatorial():
    # Verify constraints for all pairs of rows and tiny compatible tuples.
    # Uniform autocorrelation over the 8^3 dense labels at m=2.
    for j in range(1,7):
        x=np.arange(1<<(2*j))
        half=(1<<j)-1
        delta=np.array([(int(v)&half).bit_count()-(int(v)>>j).bit_count() for v in x])
        s=x[delta%8==0]
        for u in s:
            assert np.array_equal(delta[u^s]%8==0,delta[u&s]%4==0)
            assert all(int(v).bit_count()%2==0 for v in ((u&s)[delta[u^s]%8==0]))
    from itertools import product
    rows=[]
    for angles in product("01234567",repeat=3):
        p,_=row_data({'program':angles,'m':'2'})
        rows.append(4*p-1)
    a=np.asarray(rows)
    assert np.allclose(a.T@a/len(a),np.eye(4)-.25,atol=2e-14,rtol=0)
    print('Checked binary intersection relation at moment orders 1 through 6.')
    print('Checked all 512 two-spin programs and the exact covariance kernel.')

def union_checks():
    # Check collision bound by direct convolution of several mask laws.
    rng=np.random.default_rng(20261221)
    for m in range(3,10):
        for _ in range(8):
            idx=np.arange(1<<m)
            d=np.zeros(1<<m);d[0]=1.
            a=1.; loads=np.zeros(m)
            for s,p in zip(rng.integers(1,1<<m,size=m*2),rng.uniform(.001,.08,size=m*2)):
                a*=1-p
                loads[[bool((s>>j)&1) for j in range(m)]]+=p/(1-p)
                d=(1-p)*d+p*d[idx^s]
            assert a*a-1e-12<=d@d<=a*a*np.exp(2*(loads@loads))+1e-12
    print('Checked the no-fault bound on 56 overlapping fault patterns.')
if __name__=='__main__':
    check_file(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).absolute().parents[1]/'results/iqp8.csv')
    combinatorial();union_checks()
