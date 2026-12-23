"""Table S3, last row. Usage: charge_classical.py chain|star 0|1
Classical 6-bit competitors, same input, shots, trained readout and scoring as charge_circuits.py.
chain: bit x copies bit x-1 with prob p_x, else keeps.  star: bit x copies the fresh input bit with prob p_x, else keeps."""
import sys, itertools, numpy as np
fam=sys.argv[1]; part=int(sys.argv[2]); n=6; d=64; T=3000; t0=40; ntr=2000
bits=np.array([[(s>>(n-1-x))&1 for x in range(n)] for s in range(d)]); z=1.-2*bits
sets=[[x for x in range(n) if (m>>x)&1] for m in range(1,d)]; sets.sort(key=len); ST=np.array([z[:,s].prod(1) for s in sets]); iu=np.triu_indices(n)
def trans(p):                                   # W[new,old] for bits 1..5; old bit 0 already holds the new input
    W=np.ones((d,d))
    for x in range(1,n):
        src=x-1 if fam=='chain' else 0
        W*=p[x]*(bits[:,x][:,None]==bits[:,src][None,:])+(1-p[x])*(bits[:,x][:,None]==bits[:,x][None,:])
    return W*(bits[:,0][:,None]==bits[:,0][None,:])
grid=[(a,b) for a in (1.,.8,.6,.45,.3) for b in (1.,.8,.65,.5)][part::2]
for a,b in grid:
    p=[0]+[a*b**(x-1) for x in range(1,n)]; W=trans(p); R=[]
    for seed in (1,2,3):
        rng=np.random.default_rng(5000+seed); u=rng.uniform(-1,1,T); P=np.zeros((T,d)); q=np.ones(d)/d
        for t in range(T): m=q[:32]+q[32:]; q=W@np.r_[(1+u[t])/2*m,(1-u[t])/2*m]; P[t]=q
        P=np.clip(P,0,None); P/=P.sum(1,keepdims=True)
        c=np.r_[0,np.cumsum(u)]; t=np.arange(t0,T); lag=lambda k: u[t-k]; avg=lambda i,j: (c[t-i+1]-c[t-j])/(j-i+1)
        s=(u+1)/4; y=np.zeros(T+1)
        for i in range(10,T): y[i+1]=.3*y[i]+.05*y[i]*y[i-9:i+1].sum()+1.5*s[i-9]*s[i]+.1
        Y=np.c_[avg(8,15),lag(0)*lag(1),lag(0)*avg(4,7),lag(0)*avg(8,15),avg(2,3)*avg(4,7),avg(4,7)*avg(8,15),y[t+1]]
        for S in (10**4,10**6):
            F=(rng.multinomial(S,P)/S@ST.T)[t]; Z1=F[:,:n]
            for name,X in (('all63',F),('quad',np.c_[Z1,Z1[:,iu[0]]*Z1[:,iu[1]]])):
                X=np.c_[X,np.ones(len(t))]; w=np.linalg.lstsq(X[:ntr],Y[:ntr],rcond=None)[0]
                R.append((S,name,1-np.mean((X[ntr:]@w-Y[ntr:])**2,0)/np.var(Y[ntr:],0)))
    for S in (10**4,10**6):
        for name in ('all63','quad'): print(fam,a,b,S,name,' '.join('%.4f'%v for v in np.mean([r for q,m,r in R if q==S and m==name],0)))
