"""Theorem 12 (recall and parity) on small random reservoirs: exact enumeration, independent fair bits, S shots,
capacities of all parities of the last T inputs."""
import numpy as np, time, math
rng=np.random.default_rng(1)
def haar(D):
    A=rng.normal(size=(D,D))+1j*rng.normal(size=(D,D));Q,R=np.linalg.qr(A);d=np.diag(R);return Q*(d/abs(d))
def ising(n,t=2.0):
    D=2**n;H=np.zeros((D,D));idx=np.arange(D)
    z=[1-2*((idx>>q)&1) for q in range(n)]
    for i in range(n):
        for j in range(i): H+=np.diag(rng.uniform(-1,1)*z[i]*z[j])
        h=rng.uniform(.5,1.5); X=np.zeros((D,D));X[idx,idx^(1<<i)]=h;H+=X
        H+=np.diag(.3*rng.normal()*z[i])
    w,V=np.linalg.eigh(H);return (V*np.exp(-1j*w*t))@V.conj().T
def wht(a):  # along axis 0, normalised to expectation
    a=a.copy();N=a.shape[0];h=1
    while h<N:
        a=a.reshape(N//(2*h),2,h,-1);a=np.stack([a[:,0]+a[:,1],a[:,0]-a[:,1]],1).reshape(N,-1);h*=2
    return a/N
def states(n,U,T):
    D=2**n; rho=np.eye(D,dtype=complex)[None]/D
    for t in range(T):
        r=rho.reshape(-1,2,D//2,2,D//2);red=r[:,0,:,0]+r[:,1,:,1]
        new=np.zeros((2*len(rho),D,D),complex)
        for u in (0,1):
            m=np.zeros((len(rho),D,D),complex);s=u*(D//2);m[:,s:s+D//2,s:s+D//2]=red;new[u::2]=m   # newest input = lowest bit
        rho=U@new@U.conj().T
    return rho
def caps(P,S,bases=1):
    # P: hist x K probs (concatenated bases, each normalised); S shots per basis. linear readout on averaged one-hot features
    N,K=P.shape;D=K//bases;m=P.mean(0)
    G=(P-m).T@(P-m)/N; V=np.zeros((K,K))
    for b in range(bases):
        s=slice(b*D,(b+1)*D);V[s,s]=np.diag(m[s])-P[:,s].T@P[:,s]/N
    M=G+V/S if np.isfinite(S) else G
    w,Q=np.linalg.eigh(M);k=w>1e-10*max(w.max(),1e-30)
    B=wht(P-m);c=((B@Q[:,k])**2/w[k]).sum(1);c[0]=0;return c
def psi(C):
    p=(1+np.sqrt(np.clip(C,0,1)))/2;return 1+p*np.log2(p)+np.where(p<1,(1-p)*np.log2(np.maximum(1-p,1e-300)),0)
had=np.array([[1,1],[1,-1]])/2**.5;sy=np.array([[1,-1j],[1,1j]])/2**.5
def kronn(a,n):
    o=np.eye(1)
    for _ in range(n):o=np.kron(o,a)
    return o
t0=time.time();worst={}
print('n T kind S bases | MC sum_psi nS 1.386nS | IPC1 IPC2 IPC3 total | bounds: total<=min(S(2^n-1),rank)')
for n,T,reps in [(2,11,12),(3,11,8),(4,11,4),(5,10,2)]:
    deg=np.array([bin(i).count('1') for i in range(2**T)]);one=[1<<i for i in range(T)]
    for kind in('haar','ising'):
        for S,bs in [(1,1),(1,3),(3,3),(10,3),(100,3),(np.inf,3)]:
            acc=[]
            rng=np.random.default_rng(5+n)
            for r in range(reps):
                U=haar(2**n) if kind=='haar' else ising(n)
                rho=states(n,U,T)
                Ps=[]
                for a in ([np.eye(2)] if bs==1 else [np.eye(2),had,sy]):
                    W=kronn(a,n);Ps.append(np.einsum('ij,njk,ik->ni',W,rho,W.conj(),optimize=True).real)
                P=np.concatenate(Ps,1);c=caps(P,S,bs);tot=S*bs
                acc.append([c[one].sum(),psi(c[one]).sum()]+[c[deg==k].sum() for k in(1,2,3)]+[c.sum()])
            acc=np.array(acc);i=acc[:,0].argmax();N=n*S*bs
            v=acc.max(0);N_=N
            rank=(4**n-1) if bs==3 else 2**n-1
            ok=(v[0]<=min(2*math.log(2)*N,rank)+1e-6) and v[1]<=N+1e-6 and v[5]<=min(S*bs*(2**n-1),rank*1.0 if bs==1 else bs*(2**n-1))+1e-6
            for k in(1,2,3):
                if np.isfinite(S) and k<=2*math.log(2)*N: ok&= v[1+k]<=(2*math.e*math.log(2)*N/k)**k
            print(n,T,kind,S,bs,'| %.3f %.3f %g %.2f | %.3f %.3f %.3f %.3f'%(v[0],v[1],N,1.386*N,v[2],v[3],v[4],v[5]),'OK' if ok else 'VIOLATION',flush=True)
print('time',time.time()-t0)
