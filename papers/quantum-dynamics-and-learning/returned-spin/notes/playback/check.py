# Machine-precision checks of the theorems in note.tex. Dense matrices, NumPy/SciPy only.
import numpy as np,itertools,scipy.linalg as sl
rng=np.random.default_rng(3)
X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.+0j,-1]);I2=np.eye(2)
def op(n,d):
    M=np.eye(1)
    for i in range(n):M=np.kron(M,d.get(i,I2))
    return M
def fun(A,f):e,v=np.linalg.eigh(A);return (v*f(e))@v.conj().T
pw=lambda A,a:fun(A,lambda e:e**a)
trA=lambda R:np.einsum('iaib->ab',R.reshape(2,len(R)//2,2,len(R)//2))
def u1(n,field=0):return sum(J*(op(n,{i:X,i+d:X})+op(n,{i:Y,i+d:Y})+.7*op(n,{i:Z,i+d:Z}))/2 for d,J in((1,1.),(2,.6)) for i in range(n-d))+sum(field*rng.uniform(-1,1)*op(n,{i:Z}) for i in range(n))
def ising(n):return sum(op(n,{i:Z,i+1:Z}) for i in range(n-1))+sum(.9*op(n,{i:X})+.8*op(n,{i:Z}) for i in range(n))
def lind(H,t,noise):                                     # exp(t(-i[H,.]+D)) as a function on matrices (n small)
    d=len(H);I=np.eye(d);L=-1j*(np.kron(H,I)-np.kron(I,H.T))
    for K in noise:KK=K.conj().T@K;L=L+np.kron(K,K.conj())-.5*np.kron(KK,I)-.5*np.kron(I,KK.T)
    E=sl.expm(L*t);return lambda R:(E@R.ravel()).reshape(d,d)
pure=lambda th:np.outer([np.cos(th/2),np.sin(th/2)],[np.cos(th/2),np.sin(th/2)]).astype(complex)
def run(name,M,Mrev,gA,sig,p,n,L=3):
    """M: joint step on port+memory. Mrev: joint step used for playback. sig[u],p[u]: encoding with sum p sig = gA."""
    D=2**(n-1);E=lambda u,R:trA(M(np.kron(sig[u],R)));avg=lambda R:sum(p[u]*E(u,R) for u in range(len(p)))
    pi=np.eye(D)/D
    for _ in range(4000):
        q=avg(pi)
        if abs(q-pi).max()<1e-16:break
        pi=q
    pi=(pi+pi.conj().T)/2;h,ih=pw(pi,.5),pw(pi,-.5);seq=list(itertools.product(range(len(p)),repeat=L));rho={}
    for u in seq:                                        # u[0]=newest
        R=pi
        for a in reversed(u):R=E(a,R)
        rho[u]=R
    ker=lambda A,B:np.trace(A@ih@B@ih)                   # KMS metric of the steady state
    # Theorem 1: Bayes (Petz) reversed instrument of an arbitrary reservoir
    Bs=[np.array([E(a,e.reshape(D,D)).ravel() for e in np.eye(D*D)]).T for a in range(len(p))]
    def rev(a,Yy):W=ih@Yy@ih;return h@(Bs[a].conj().T@W.ravel()).reshape(D,D)@h
    ig=pw(gA,-.5);lam=[(ig@s@ig).conj() for s in sig]
    def play(u,R,step):
        for a in u:R=step(a,R)
        return np.trace(R)
    own=lambda a,R:trA(np.kron(lam[a],np.eye(D))@Mrev(np.kron(gA,R)))
    e1=e2=0;neg=0;K=np.zeros((len(seq),)*2);G=K.copy()
    for i,u in enumerate(seq):
        for j,w in enumerate(seq):
            k=ker(rho[u],rho[w]);K[i,j]=k.real;e1=max(e1,abs(k-play(u,rho[w],rev)));g=play(u,rho[w],own);G[i,j]=g.real
            c=ker(rho[u].conj(),rho[w]);hid=2*np.real(ker(rho[u].imag*1j,rho[w].imag*1j));e2=max(e2,abs(g-c),abs(k-g-hid) if abs(pi.imag).max()<1e-12 else 9)
    sw=np.sqrt([np.prod([p[a] for a in u]) for u in seq]);W=lambda A:np.linalg.eigvalsh(sw[:,None]*(A+A.T-2)/2*sw)[::-1]
    norm=abs(sum(np.prod([p[a] for a in u])*K[i] for i,u in enumerate(seq))-1).max()
    print(f'{name:44s} Thm1 {e1:.0e} | Thm2 {e2:.0e} | mean kernel=1: {norm:.0e} | ordered spectra, each sign: {bool((W(G)<=W(K)+1e-9).all() and (-W(G)[::-1]<=W(K)+1e-9).all())} | K-1 max {abs(K-1).max():.2f}, playback-1 max {abs(G-1).max():.2f}, steady purity x D {np.trace(pi@pi).real*D:.2f}',flush=True)
ad=lambda U:(lambda R:U@R@U.conj().T)
if __name__=='__main__':
    n=5;th=[0,2*np.pi/3,4*np.pi/3];S3=[pure(a) for a in th];P3=[1/3]*3;mix=np.eye(2)/2
    U=sl.expm(-2j*u1(n));V=sl.expm(-1.5j*ising(n))
    run('U(1) chain, strong inputs',ad(U),ad(U),mix,S3,P3,n);run('Ising chain, strong inputs',ad(V),ad(V),mix,S3,P3,n)
    A=rng.normal(size=(32,32))+1j*rng.normal(size=(32,32));Q=np.linalg.qr(A)[0]
    run('Haar random (no symmetry): own playback',ad(Q),ad(Q),mix,S3,P3,n);run('Haar random: playback by U^T',ad(Q),ad(Q.T),mix,S3,P3,n)
    b=.6;s2=[pure(0),pure(np.pi)];p2=[(1+b)/2,(1-b)/2];gA=np.diag([(1+b)/2,(1-b)/2]).astype(complex)
    run('U(1) chain, biased background .6',ad(U),ad(U),gA,s2,p2,n)
    c=np.sqrt(1-b*b)*.9;s2b=[np.array([[(1+b)/2,x],[x,(1-b)/2]],complex) for x in(c/2,-c/2)]
    run('same, coherent (X) inputs',ad(U),ad(U),gA,s2b,[.5,.5],n)
    run('Ising chain, biased background .6',ad(V),ad(V),gA,s2,p2,n)
    m=4;H=u1(m);H2=ising(m);dep=[np.sqrt(.03)*op(m,{i:q}) for i in range(m) for q in(X,Y,Z)];dz=[np.sqrt(.1)*op(m,{i:Z}) for i in range(m)]
    M=lind(H2,1.5,dep);run('Ising + depolarising noise',M,M,mix,S3,P3,m)
    M=lind(H,2.,dz);run('biased U(1) + dephasing noise',M,M,gA,s2,p2,m)
    lo=np.array([[0,1],[0,0]],complex);th_=[np.sqrt(.06*(1+b)/2)*op(m,{i:lo}) for i in range(m)]+[np.sqrt(.06*(1-b)/2)*op(m,{i:lo.T}) for i in range(m)]
    M=lind(H,2.,th_);run('biased U(1) + matching thermal damping',M,M,gA,s2,p2,m)
    cold=[np.sqrt(.06)*op(m,{i:lo}) for i in range(m)];M=lind(H,2.,cold);run('biased U(1) + cold damping (mismatch)',M,M,gA,s2,p2,m)
    # charge law: g(s) for Z input
    for n,Um in((5,sl.expm(-2j*u1(5))),(6,sl.expm(-2j*u1(6))),(7,sl.expm(-.7j*u1(7,1.))),(6,sl.expm(-1.5j*ising(6)))):
        D=2**(n-1);R=np.kron(Z,np.eye(D))/(2*D);g=[];tot=0
        for s in range(6000):
            R=Um@R@Um.conj().T;g.append(np.trace(np.kron(Z,np.eye(D))@R).real);x=trA(R);tot=tot+x;R=np.kron(mix,x)
            if np.linalg.norm(x)<1e-15:break
        g=np.array(g);QB=sum(op(n-1,{i:Z}) for i in range(n-1))/(2*D);print(f'charge law n={n}: sum g = {g.sum():.10f}, mean exit time = {(g*np.arange(1,len(g)+1)).sum():.8f}, |sum of all responses - total memory charge| = {abs(tot-2*QB).max():.1e}, min g {g.min():.1e}')
