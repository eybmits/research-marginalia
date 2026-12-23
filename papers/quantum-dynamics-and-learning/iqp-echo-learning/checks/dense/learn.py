"""Echo calibration followed by ordinary IQP batch generation.

Execute from the checks folder after compiling dense/exact.cpp to build/exact.
Default runs small direct physical consistency checks. --run executes the
full comparison. No hardware access. See the README for statistical details.
"""
import argparse, csv
from pathlib import Path
import math
import subprocess
import numpy as np

def masks(m):
    return [1<<i for i in range(m)]+[(1<<i)|(1<<j) for i in range(m) for j in range(i+1,m)]
def fw(v):
    x=v.copy()
    w=1
    while w<len(x):
        b=x.reshape(-1,2,w)
        s=b[:,0].copy()
        b[:,0]=s+b[:,1]
        b[:,1]=s-b[:,1]
        w*=2
    return x
def ideal(m,label):
    t=np.zeros(1<<m)
    t[masks(m)]=list(map(int,label))
    return abs(fw(np.exp(1j*math.pi/8*fw(t)))/len(t))**2
def noisy(m,label,r):
    cmd=f'{m} {label} {r}\n'
    s=subprocess.check_output(['build/exact'],input=cmd,text=True)
    p=np.fromstring(s,sep=' ')
    assert len(p)==1<<m and np.min(p)>-1e-10 and abs(p.sum()-1)<1e-10
    p=np.maximum(p,0)
    return p/p.sum()
def direct(m,label,r,echo=False):
    """Computational basis with TWO physical noisy pulses, distinct from C++."""
    p=15/16*(1-math.sqrt(1-16*r/15))
    g=dict(zip(masks(m),map(int,label),strict=True))
    idx=np.arange(1<<m)
    sign=np.array([(-1)**x.bit_count() for x in range(1<<m)])
    x=np.ones((len(idx),len(idx)),complex)/len(idx)
    for mask in g:
        if mask.bit_count()==1 and not echo:
            t=np.exp(1j*math.pi/8*g[mask]*sign[idx&mask])
            x*=t[:,None]*t.conj()[None,:]
    for j in reversed(range(m)):
        for i in reversed(range(j)):
            h,l=1<<j,1<<i
            mask=h|l
            for f in [1,-1 if echo else 1]:
                t=np.exp(1j*f*math.pi/16*g[mask]*sign[idx&mask])
                x*=t[:,None]*t.conj()[None,:]
                y=(1-p)*x
                for c in [0,h,l,mask]:
                    w=idx^c
                    for b in [0,h,l,mask]:
                        if c|b:
                            s=sign[w&b]
                            y+=(p/15)*x[w[:,None],w[None,:]]*s[:,None]*s[None,:]
                x=y
    H=sign[idx[:,None]&idx[None,:]]
    return ((x@H)*H).sum(axis=0).real/len(idx)
def echo_dist(m,r):
    """Walsh transform of independent pair errors. Returns all word masses."""
    w=np.array([j.bit_count() for j in range(1<<m)])
    cnt=w*(2*m-w-1)//2
    p=fw(np.power(1-16*r/15,cnt.astype(float)))/(1<<m)
    assert np.min(p)>-1e-10
    return np.maximum(p,0)
def train(m,r,t,trials,rng):
    # The sum of t measured Hamming weights is sampled from a t-fold
    # convolution. This is equivalent to drawing the t echo records.
    w=np.array([j.bit_count() for j in range(1<<m)])
    mass=np.bincount(w,weights=echo_dist(m,r),minlength=m+1)
    assert np.allclose(mass@np.arange(m+1),m/2*(1-(1-16*r/15)**(m-1)))
    d=np.array([1.])
    for _ in range(t): d=np.convolve(d,mass)
    k=rng.choice(len(d),size=trials,p=d/d.sum())
    rhat=(15/16)*(1.-np.maximum(0.,1.-2.*k/(m*t))**(1./(m-1)))
    return rhat,k

def reference_models(m,label,r,p):
    from scipy.optimize import minimize
    n=1<<m
    idx=np.arange(n)
    ss=np.array(masks(m))
    # Small-program twin, including depolarization after each pulse.
    # X-type errors in a product of Pauli channels leave the X readout alone.
    sig=np.array([i.bit_count()&1 for i in range(n)])
    hats=fw(echo_dist(m,r))
    for mask,dig in zip(ss,map(int,label)):
        hats[sig[idx&mask]==1]*=math.cos(dig*math.pi/8)**2
    twin=fw(hats)/n
    assert twin.min()>0 and abs(twin.sum()-1)<1e-9
    # Population maximum likelihood Ising model with all fields and pairs.
    pstats=fw(p)[ss]
    def objective(b):
        J=np.zeros(n);J[ss]=b
        x=fw(J)
        eta=x.max()
        w=np.exp(x-eta)
        return math.log(w.sum()/n)+eta-b@pstats, fw(w/w.sum())[ss]-pstats
    opt=minimize(objective,np.zeros(len(ss)),jac=True,method='L-BFGS-B',
        options={'gtol':1e-10,'ftol':1e-15,'maxiter':1000})
    J=np.zeros(n);J[ss]=opt.x
    x=fw(J);q=np.exp(x-x.max());q/=q.sum()
    gap=abs(fw(q)[ss]-pstats).max()
    assert gap<1e-6
    return twin,q,gap

def inspect():
    rng=np.random.default_rng(81575)
    worst=0.; cases=0
    for m in range(2,8):
        for r in [0.,.001,.018,.1]:
            label=''.join(str(x) for x in rng.integers(8,size=m*(m+1)//2))
            p=direct(m,label,r)
            h=direct(m,label,r,echo=True)
            probs=noisy(m,label,r)
            assert np.allclose(noisy(m,label,0),ideal(m,label),atol=1e-11)
            worst=max(worst,abs(p-probs).max(),abs(echo_dist(m,r)-h).max())
            cases+=2
    print(f'{cases} comparisons to direct two-pulse density matrices, 2–7 qubits')
    print(f'Maximum absolute probability error {worst:.3g}')
    assert worst<1e-11

def simulate(out,m,repeats,trials):
    """Paired MC estimate of E_training TV(P^k,G^k) under P^k, k=m."""
    N=m*(m-1)//2;D=1<<m
    for rep in range(repeats):
        seed=172471+m*1000+rep
        rng=np.random.default_rng(seed)
        label=''.join(str(x) for x in rng.integers(8,size=m*(m+1)//2))
        t=ideal(m,label)
        programs=[]
        for offset in [-.4,0.,.4]:
            lam=.5*math.log(m)+offset
            r=lam/N
            p=noisy(m,label,r)
            programs.append((offset,r,p))
        for offset,r,p in programs:
            a=(1-r)**N
            pulses=15/16*(1-math.sqrt(1-16*r/15))
            twin,ising,iserr=reference_models(m,label,r,p)
            words=rng.choice(D,size=(trials,m),p=p)
            base=np.log(p[words]*D).sum(axis=1)
            mu=t[words]*D-1.
            def tv(logg):
                z=-np.expm1(np.minimum(0.,logg-base))
                return np.mean(z),np.std(z,ddof=1)/math.sqrt(trials)
            uniform,unif_se=tv(0.)
            tv_is=tv(np.log(ising[words]*D).sum(axis=1))[0]
            tv_tw=tv(np.log(twin[words]*D).sum(axis=1))[0]
            def kl(q):
                return m*np.dot(p,np.log(p/q))
            kl_u=kl(1./D);kl_is=kl(ising);kl_tw=kl(twin)
            opposite=programs[2 if offset<=0 else 0][2]
            alt,alt_se=tv(np.log(opposite[words]*D).sum(axis=1))
            for shots in [0,4,16,64,256]:
                if shots==0:
                    rhat=np.full(trials,r)
                    mix=np.full(trials,a)
                else:
                    rhat,B=train(m,r,shots,trials,rng)
                    mix=np.minimum(2/math.sqrt(m),(1-15/(16*shots))**B)
                z_values,z_counts=np.unique(mix,return_counts=True)
                scores=np.zeros(len(z_values))
                for start in range(0,len(z_values),64):
                    block=z_values[start:start+64,None]
                    scores[start:start+64]=kl_u-m*(np.log1p(block*(D*t-1))@p)
                kl_mix=z_counts@scores/trials
                model=np.maximum(0,1+mix[:,None]*mu)
                with np.errstate(divide='ignore'):
                    gap,se=tv(np.log(model).sum(axis=1))
                out.writerow([m,offset,seed,label,N*r,r,pulses,a,shots,trials,
                              N*np.mean(abs(rhat-r)),m*np.mean(mix),
                              uniform,unif_se,gap,se,alt,alt_se,tv_tw,tv_is,iserr,kl_u,kl_tw,kl_is,kl_mix])
if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument('--run',action='store_true')
    parser.add_argument('--trials',type=int,default=30000)
    parser.add_argument('--sizes',default='8:24,10:20,12:16,14:4')
    parser.add_argument('--dest',default='build/deployment.csv')
    args=parser.parse_args()
    if args.run:
        with open(args.dest,'w') as f:
            out=csv.writer(f)
            out.writerow('m offset seed program lambda effective_r pulse_p a echo_shots_or_zero_for_known_rate mc_trials mean_abs_lambda_error mean_clean_calls tv_uniform se_uniform tv_generator se_generator tv_other_offset se_other_offset tv_twin tv_ising ising_max_gradient kl_uniform kl_twin kl_ising kl_generator'.split())
            for s in args.sizes.split(','):
                m,n=map(int,s.split(':'))
                simulate(out,m,n,args.trials)
                f.flush()
                print(f'{n} programs checked on m={m}, three offsets',flush=True)
    else:
        inspect()
