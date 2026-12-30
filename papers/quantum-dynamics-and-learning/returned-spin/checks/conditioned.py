# Well-mixed environment, all other inputs |0>. Exact: only populations (number k of hidden 1s) and one coherence matter, so m can be large.
# Test: is the channel input i -> output i+t still not entanglement breaking when other outputs are post-selected on |0>?
#  mode: 'none' (trace others), 'later n' (n outputs after j), 'all' (every other output, n -> large on both sides)
import sys,numpy as np,scipy.optimize as so
from scipy.stats import binom
from mixed import hidden
def noise(m,g):                                                        # N[k',k]
    N=np.zeros((m+1,m+1))
    for k in range(m+1):N[:,k]=np.convolve(binom.pmf(np.arange(k+1),k,1-g/2),binom.pmf(np.arange(m-k+1),m-k,g/2))
    return N
def ops(m,b):                                                          # contact with input b: output 0 / output 1
    k=np.arange(m+1);O=[np.zeros((m+1,m+1)) for _ in(0,1)]
    for q in k:
        if q<m:O[0][q+b,q]=(m-q)/m
        if q>0:O[1][q-1+b,q]=q/m
    return O
def margin(m,g,cond,n,tmax=12):                                        # >0: entanglement breaking at every delay; also success probability at the best delay
    N=noise(m,g);n1=noise(m-1,g);Z=ops(m,0);I=ops(m,1);pre=N@(Z[0] if cond=='all' else Z[0]+Z[1])
    p=np.zeros(m+1);p[0]=1
    for _ in range(int(min(6000,40*m+20/g))):
        q=pre@p;q/=q.sum()
        if abs(q-p).max()<1e-15:break
        p=q
    f=np.ones(m+1)
    for _ in range(n if cond!='none' else 0):f=(N@Z[0]).T@f;s=f.max();f=f/s if cond=='all' else f
    mid=(lambda O:O[0]) if cond=='all' else (lambda O:O[0]+O[1])
    x=[N@mid(ops(m,a))@p/2 for a in(0,1)]
    k=np.arange(m+1);c=(p*(m-k)/m)[:m]+(0 if cond=='all' else (p*k/m)[1:]);c=(1-g)*(n1@c)/2          # coherence of spin i, others: m-1 spins
    kk=np.arange(m);best=(9,0,0)
    # other spins only, while spin i waits: input 0 replaces one of the m-1 others
    W0=np.zeros((m,m));W1=np.zeros((m,m))
    for q in kk:
        W0[q,q]=(m-1-q)/m
        if q:W1[q-1,q]=q/m
    F=f@N
    for t in range(1,tmax+1):
        Pp=np.array([[F@(Z[o]@x[a]) for o in(0,1)] for a in(0,1)]);C=F[:m]@c/m;v=(Pp[0,1]*Pp[1,0]-C*C)/Pp.sum()**2
        if v<best[0]:best=(v,t,Pp.sum())
        x=[N@mid(Z)@y for y in x];c=(1-g)*(n1@((W0 if cond=='all' else W0+W1)@c))
    return best
def limit(m,cond,n):                                                   # largest noise at which the test still sees quantum memory
    f=lambda lg:margin(m,np.exp(lg),cond,n)[0];lo,hi=np.log(hidden(m)*.5),np.log(.6);g=np.linspace(lo,hi,25);s=[f(x)<0 for x in g];i=max(j for j,y in enumerate(s) if y)
    return np.exp(so.brentq(lambda x:1 if f(x)>=0 else -1,g[i],g[i+1],xtol=1e-4))
if __name__=='__main__':
    m=int(sys.argv[1]);r=[limit(m,'none',0),limit(m,'later',2),limit(m,'later',10),limit(m,'all',max(60,8*m))];e=margin(m,.98*r[3],'all',max(60,8*m))
    print(f'm={m}: Theorem 3 {hidden(m):.5g} | exact |0> unconditioned {r[0]:.5g} | 2 later outputs {r[1]:.4g} | 10 later {r[2]:.4g} | all others {r[3]:.4g} (best delay {e[1]}, x m^2 = {r[3]*m*m:.2f}) | returned spin {1/(m+1):.4g} | remaining window {1/(m+1)/r[3]:.2f}',flush=True)
