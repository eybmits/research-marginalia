"""Table S3. Usage: charge_circuits.py seed interaction dephasing
Where does the extra memory of a coherent charge-conserving circuit come from?
lam scales the interaction phase of each gate (0 = free fermions, 1 = original);
q = local dephasing after each gate (0 = coherent, 1 = classical exclusion process).
PREDICTION: if lam=0 or q=1, an m-qubit Z string contains only products of exactly m inputs, so linear memory uses at most n=6 features."""
import sys, numpy as np
seed,lam,q=int(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3]); n=6; d=64; T=3000; t0=40; ntr=2000; v=1/3
rng=np.random.default_rng(seed)
def haar(k): Q,r=np.linalg.qr(rng.normal(size=(k,k))+1j*rng.normal(size=(k,k))); return Q*(np.diag(r)/abs(np.diag(r)))
def gate():
    G=np.zeros((4,4),complex); G[0,0],G[3,3]=np.exp(2j*np.pi*rng.random(2)); G[1:3,1:3]=haar(2)
    free=np.linalg.det(G[1:3,1:3])/G[0,0]; G[3,3]=free*np.exp(1j*lam*np.angle(G[3,3]/free)); return G
idx=np.arange(d); step=[]; W=np.eye(d)
for par in (0,1):
    for i in range(par,n-1,2):
        G=gate(); x=idx[:,None]^idx[None,:]; g=np.kron(np.kron(np.eye(2**i),G),np.eye(2**(n-i-2))); W=abs(g)**2@W
        step.append((i,G,g,(1-q)**(((x>>(n-1-i))&1)+((x>>(n-2-i))&1)).astype(float)))
V=np.eye(d)
for _,_,g,_ in step: V=g@V
def ev(X):                                  # X: (...,d,d)
    if q==1: Y=np.zeros_like(X); Y[...,idx,idx]=X[...,idx,idx]@W.T; return Y     # classical exclusion process (inputs are diagonal)
    if q==0: return V@X@V.conj().T
    sh=X.shape
    for i,G,_,D in step:                    # local gate on both sides, then local dephasing
        X=(G@X.reshape(-1,4,2**(n-i-2)*d)).reshape(-1,4,2**(n-i-2)); X=(G.conj()@X).reshape(sh)*D
    return X
def tr1(X): return X[:32,:32]+X[32:,32:]
def inj(B,a,b): X=np.zeros((d,d),complex); X[:32,:32]=a*B; X[32:,32:]=b*B; return X
z=1.-2*np.array([[(s>>(n-1-x))&1 for x in range(n)] for s in range(d)])
sets=[[x for x in range(n) if (m>>x)&1] for m in range(1,d)]; sets.sort(key=len); ln=np.array([len(s) for s in sets]); ST=np.array([z[:,s].prod(1) for s in sets])
diag=lambda X: ST@np.diag(X).real
# exact kernels: linear a(j), quadratic b(j,k); other inputs averaged
J=80; X=ev(inj(np.eye(32)/32,.5,-.5)); a=[]; off=[]; Bs=[]
for j in range(J): a.append(diag(X)); w=d*np.sum(abs(X)**2); off.append((w,w-np.sum(a[-1]**2))); Bs.append(tr1(X)); X=ev(inj(Bs[-1],.5,.5))
a=np.array(a); S1=v*a.T@a; S2=np.zeros((63,63))
def injb(B,a,b): X=np.zeros((len(B),d,d),complex); X[:,:32,:32]=a*B; X[:,32:,32:]=b*B; return X
X=ev(injb(np.array(Bs[:24]),.5,-.5)); bk=[]
for k in range(24): b=np.einsum('sd,gdd->gs',ST,X).real; S2+=v*v*b.T@b; bk.append(b); X=ev(injb(X[:,:32,:32]+X[:,32:,32:],.5,.5))
rank=lambda M: int(np.sum(np.linalg.eigvalsh(M)>1e-13*np.trace(M)))
tag=f'{seed} {lam} {q}'
print(tag,'linmass',' '.join('%.3e'%np.trace(S1[np.ix_(ln==m,ln==m)]) for m in range(1,7)))
print(tag,'quadmass',' '.join('%.3e'%np.trace(S2[np.ix_(ln==m,ln==m)]) for m in range(1,7)))
print(tag,'ranks',rank(S1),rank(S2))
for j in (1,2,4,8,12,16,24): print(tag,'kernel',j,'%.3e %.3e %.3e'%(np.sum(a[j-1][ln==1]**2),np.sum(a[j-1][ln>1]**2),off[j-1][1]))
# trajectory
rng=np.random.default_rng(5000+seed); u=rng.uniform(-1,1,T); P=np.zeros((T,d)); rho=np.eye(d)/d
for t in range(T): rho=ev(inj(tr1(rho),(1+u[t])/2,(1-u[t])/2)); P[t]=np.diag(rho).real
P=np.clip(P,0,None); P/=P.sum(1,keepdims=True); E=(P@ST.T)[t0:]; tot=np.cov(E.T)
mean=P[t0:].mean(0); C=(ST*mean)@ST.T-E.T@E/len(E)
for S in (10**4,10**6):
    iv=np.linalg.inv(tot+C/S); one=ln==1; iv1=np.linalg.inv((tot+C/S)[np.ix_(one,one)])
    print(tag,'cap',S,'%.3f %.3f %.3f'%(np.sum(iv*S1),np.sum(iv1*S1[np.ix_(one,one)]),np.sum(iv*S2)))
c=np.r_[0,np.cumsum(u)]; t=np.arange(t0,T); lag=lambda k: u[t-k]; avg=lambda i,j: (c[t-i+1]-c[t-j])/(j-i+1)
s=(u+1)/4; y=np.zeros(T+1)
for i in range(10,T): y[i+1]=.3*y[i]+.05*y[i]*y[i-9:i+1].sum()+1.5*s[i-9]*s[i]+.1
Y=np.c_[avg(8,15),lag(0)*lag(1),lag(0)*avg(4,7),lag(0)*avg(8,15),avg(2,3)*avg(4,7),avg(4,7)*avg(8,15),y[t+1]]
# knock-out: remove the linear part from every string of length != 1 and the quadratic part from every string of length != 2
um=np.array([u[t-j] for j in range(40)]); Lp=um.T@a[:40]; Qp=np.zeros_like(Lp)
for k in range(24):
    for g in range(24):
        old=t-k-g-1; Qp+=(u[t-k]*np.where(old>=0,u[old],0))[:,None]*bk[k][g]
KO=Lp*(ln!=1)+Qp*(ln!=2)
for S in (10**4,10**6):
    F0=(rng.multinomial(S,P)/S@ST.T)[t]
    for name,F in (('task',F0),('knock',F0-KO),('Zonly',F0[:,:6])):
      F=np.c_[F,np.ones(len(t))]; w=np.linalg.lstsq(F[:ntr],Y[:ntr],rcond=None)[0]
      print(tag,name,S,' '.join('%.4f'%r for r in 1-np.mean((F[ntr:]@w-Y[ntr:])**2,0)/np.var(Y[ntr:],0)))
