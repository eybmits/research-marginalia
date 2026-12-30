# Theorem A: any static charge-conserving U on n qubits (port+memory), memory starts maximally mixed, one input +-z.
# g(s)=mean of input sign x Z of s-th discarded qubit. Claims: sum_{s=0}^S c_s <= 2n-1 for all S; weighted signal sum_s (1-(s-1)/S) g(s) >= 1-2(n-1)/S.
import numpy as np,scipy.linalg as sl
r=np.random.default_rng(0)
def pop(n):return np.array([bin(i).count('1') for i in range(2**n)])
def haar(d):
    q,t=np.linalg.qr(r.normal(size=(d,d))+1j*r.normal(size=(d,d)));return q*(np.diag(t)/abs(np.diag(t)))
def block(n,gen):
    p=pop(n);U=np.zeros((2**n,2**n),complex)
    for k in range(n+1):i=np.where(p==k)[0];U[np.ix_(i,i)]=gen(len(i))
    return U
def perm(n,order):                                                       # permutation of qubits: a shift register
    U=np.zeros((2**n,2**n))
    for i in range(2**n):
        b=[(i>>(n-1-a))&1 for a in range(n)];U[int(''.join(str(b[a]) for a in order),2),i]=1
    return U
def signal(U,n,S):
    D=2**(n-1);z=np.concatenate([np.ones(D),-np.ones(D)]);M=np.diag(z).astype(complex);g=[]
    for _ in range(S):
        R=U@M@U.conj().T;g.append((z*np.diag(R).real).sum()/(2*D));x=R[:D,:D]+R[D:,D:];M=np.kron(np.eye(2),x)/2
    return np.array(g)
def ham(n,h,J=1.):
    X=np.array([[0,1],[1,0]]);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1,-1]);o=lambda A,i:np.kron(np.kron(np.eye(2**i),A),np.eye(2**(n-1-i)))
    return sum(J*(o(X,i)@o(X,i+1)+o(Y,i)@o(Y,i+1)+.7*o(Z,i)@o(Z,i+1)) for i in range(n-1))+sum(h*r.uniform(-1,1)*o(Z,i) for i in range(n))
for n in(3,5,7):
    S=4*n
    for name,U in(('random in each charge sector',block(n,haar)),('shift register',perm(n,list(range(1,n))+[0])),('chain, t=1',sl.expm(-1j*ham(n,0))),('disordered chain h=8, t=.3',sl.expm(-.3j*ham(n,8))),('memory never coupled',np.eye(2**n))):
        g=signal(U,n,S);c=1-np.cumsum(g);w=1-np.arange(S)/S
        print(f'n={n} {name:29s} max_s|g|={abs(g).max():.3f} (>= {1/(4*n):.3f})  weighted signal={(w*g).sum():.3f} (>= {1-2*(n-1)/S:.3f})  sum c={1+max(np.cumsum(c)):.2f} (<= {2*n-1})',flush=True)
