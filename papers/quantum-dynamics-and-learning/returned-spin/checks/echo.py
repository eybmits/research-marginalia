# Port qubit (maximally mixed stream) meets hidden memory through ANY unitary U each step. Classical memory: memory is measured (dephased) after every contact.
# G_ab(t): response of outgoing <sigma_b> t steps after input (1+sigma_a)/2, t>=1.  Claim 1: sum_{t>=1} ||G(t)||_1^2 <= 1 classical, <= 9 quantum.
# Claim 2 (each frequency w, one unknown real number J): |R(w)+J|^2 <= S(w), R=sum_t tr G(t) e^{iwt}, S=1+2 sum_t C(t) cos wt, C=sum_a <sigma_a(0) sigma_a(t)>_connected.
import numpy as np,scipy.linalg as sl,scipy.optimize as so
r=np.random.default_rng(1)
P=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.diag([1.+0j,-1])];I2=np.eye(2)
def haar(d):
    q,t=np.linalg.qr(r.normal(size=(d,d))+1j*r.normal(size=(d,d)));return q*(np.diag(t)/abs(np.diag(t)))
def run(U,T,classical,bias=None):
    D=len(U)//2;deph=(lambda y:np.diag(np.diag(y))) if classical else (lambda y:y)
    def full(p,x):return (U@np.kron(p,x)@U.conj().T).reshape(2,D,2,D)
    def step(p,x):return deph(np.einsum('aiaj->ij',full(p,x)))
    def out(x):R=np.einsum('aibi->ab',full(I2/2,x));return np.array([np.trace(s@R).real for s in P])
    rho=np.eye(D)/D+0j                                        # invariant because U is unitary and dephasing is unital
    G=np.zeros((T,3,3));C=np.zeros(T);F0=full(I2/2,rho);J=0
    for a in range(3):
        x=step(P[a]/2,rho);y=deph(np.einsum('aibj,ba->ij',F0,P[a]))
        for t in range(T):G[t,a]=out(x);C[t]+=out(y)[a];x=step(I2/2,x);y=step(I2/2,y)
        if classical:                                          # J = E[n.s] in the same contact, conditional on the record (not visible at the port)
            Fa=full(P[a]/2,rho);J+=sum(np.trace(Fa[:,k,:,k]).real*np.trace(P[a]@F0[:,k,:,k]).real/np.trace(F0[:,k,:,k]).real for k in range(D))
    return G,C,J
nuc=lambda G:sum(np.linalg.svd(g,compute_uv=False).sum()**2 for g in G)
def spec(G,C,J):
    w=np.linspace(0,np.pi,181);t=np.arange(1,len(C)+1);R=(np.trace(G,axis1=1,axis2=2)*np.exp(1j*np.outer(w,t))).sum(1);S=1+2*(C*np.cos(np.outer(w,t))).sum(1)
    d=abs(R[:,None]-R[None])-np.sqrt(np.maximum(S,0))[:,None]-np.sqrt(np.maximum(S,0))[None];return (abs(R+J)**2-S).max(),d.max(),S.min()
def op(A,i,n):return np.kron(np.kron(np.eye(2**i),A),np.eye(2**(n-i-1)))
def ham(n,kind,t):
    if kind=='heis':H=sum(op(p,i,n)@op(p,i+1,n) for p in P for i in range(n-1))
    if kind=='ising':H=sum(op(P[2],i,n)@op(P[2],i+1,n) for i in range(n-1))+sum(1.05*op(P[0],i,n)+.5*op(P[2],i,n) for i in range(n))
    if kind=='star':H=sum(op(p,0,n)@op(p,i,n)*(.5+i/n) for p in P for i in range(1,n))
    return sl.expm(-1j*t*H)
def shift(n):
    U=np.zeros((2**n,2**n))
    for i in range(2**n):U[(i>>1)|((i&1)<<(n-1)),i]=1
    return U.astype(complex)
if __name__=='__main__':
    print('system                       | quantum: sum ||G||_1^2, two-frequency excess | classical (measured memory): sum, max(|R+J|^2-S), two-frequency excess (must be <=0)')
    T=300
    for nm,U in(('swap one qubit',shift(2)),('delay line, 3 hidden qubits',shift(4)),('Haar, 1 hidden',haar(4)),('Haar, 3 hidden',haar(16)),('Heisenberg chain 1+4, t=.8',ham(5,'heis',.8)),('Heisenberg chain 1+4, t=.2',ham(5,'heis',.2)),('chaotic Ising 1+4, t=.8',ham(5,'ising',.8)),('central spin 1+4, t=.6',ham(5,'star',.6)),('central spin 1+1, t=.6',ham(2,'star',.6))):
        q=run(U,T,0);c=run(U,T,1);print(f'{nm:28s} | {nuc(q[0]):.3f}  {spec(*q)[1]:+.3f} | {nuc(c[0]):.3f}  {spec(*c)[0]:+.3f}  {spec(*c)[1]:+.3f}',flush=True)
    worst=[0,-9,-9]
    for _ in range(1500):
        D=int(r.choice([2,3,4,6]));U=haar(2*D) if r.random()<.5 else sl.expm(1j*r.uniform(.2,2)*(lambda A:A+A.conj().T)(r.normal(size=(2*D,2*D))+1j*r.normal(size=(2*D,2*D)))/2)
        G,C,J=run(U,60,1);s=spec(G,C,J);worst=[max(worst[0],nuc(G)),max(worst[1],s[0]),max(worst[2],s[1])]
    print('1500 random classical devices: worst sum %.4f, worst |R+J|^2-S %.2e, worst two-frequency excess %.3f'%tuple(worst))
