"""Theorem 9 with many learners. Usage: learner_fast.py qubits T eps C m learners tests seed
Random gates make the final state Haar random, and the loss replaces the outcome by a uniform one with probability 1-(1-eps)^T.
So each run is drawn directly from that law instead of gate by gate, which allows thousands of independent learners."""
import sys, math, numpy as np
from paper_numbers import Eabs, right
n,T,eps,C,m,learners,ntest=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),*map(int,sys.argv[4:8]); N=2**n; rng=np.random.default_rng(int(sys.argv[8]))
Z=np.array([[1-2*((k>>i)&1) for i in range(n)] for k in range(N)],float); s=(1-eps)**T
def runs(B):                                   # ideal means <Z_i> and measured signs z_i
    p=rng.exponential(size=(B,N)); p/=p.sum(1,keepdims=True); y=(np.cumsum(p,1)<rng.random(B)[:,None]).sum(1).clip(0,N-1)
    lost=rng.random(B)>=s; y[lost]=rng.integers(0,N,lost.sum()); return p@Z,Z[y]
good=0; up=0; tot=0; per=[]
for l in range(learners):
    sg=rng.choice([-1.,1.],size=n); ok=[]
    for i in range(n):
        ex,z=runs(m); x=z[:,i]*np.sign(ex@sg); up+=(x*sg[i]>0).sum(); tot+=m
        c=np.cumsum(x); hit=np.flatnonzero(abs(c)==C); end=c[hit[0]] if len(hit) else c[-1]; ok.append(np.sign(end)*sg[i])
    per.append(np.mean(ok))
per=np.array(per); p=.5+s*Eabs(n)/math.sqrt(n)/2; q2=2*right(p,C,m)-1
ex,z=runs(ntest); v=(z*ex).mean(1)*math.sqrt(N+1); r=v.mean(); er=v.std()/ntest**.5; a=per.mean(); ea=per.std()/learners**.5
print(f'n={n} T={T} eps={eps} C={C} m={m}, {learners} learners')
print(f'  chance of a right step  {up/tot:.5f} +- {.5/tot**.5:.5f}   exact {p:.5f}')
print(f'  2q-1 (learned signs)   {a:.4f} +- {ea:.4f}     exact {q2:.4f}')
print(f'  ideal readout          {r:.4f} +- {er:.4f}     exact {s/math.sqrt(N+1):.4f}')
print(f'  score                  {a*r:.4f} +- {math.hypot(a*er,r*ea):.4f}     exact {q2*s/math.sqrt(N+1):.4f}')
