# Written by the checking agent: a probe-only attack that finds the hidden memory after about sqrt(D) steps (Theorem 8 is tight for its family).
import numpy as np
rng=np.random.default_rng(3)
# one long run, always load 0, look for eventual periodicity of emitted bits
def detect(e,k):
    q=len(e);tail=e[-k:]
    s=e.tobytes();return s.rfind(tail.tobytes(),0,q-1)>=0
for m in (8,10,12,14,16):
    D=2**m;H=D//2;k=2*m;row=[]
    for c in (0.3,0.6,1,1.5,2,2.5):
        q=int(c*D**.5)+k;ok=0;T=150
        for _ in range(T):
            s=rng.permutation(D);w=rng.integers(H);e=np.empty(q,np.uint8)
            for t in range(q):
                y=s[w];e[t]=y//H;w=y%H
            ok+=detect(e,k)
            ok+=not detect(rng.integers(0,2,q).astype(np.uint8),k)
        row.append('q=%d:%.2f'%(q,ok/2/T))
    print(m,'bound q>=%.0f'%((D/12)**.5),row,flush=True)
