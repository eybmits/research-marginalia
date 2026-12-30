# Reproduces the referee's counterexamples to over-broad statements in an earlier draft.
import numpy as np,scipy.linalg as sl
from check import *
# 1. |eigenvalues| of G are NOT ordered below those of K one by one; signs separately are.
al=[np.pi/4+.3,np.pi/4-.3];al=al+[a+np.pi for a in al];s=[(I2+np.cos(a)*X+np.sin(a)*Y)/2 for a in al]
K=np.array([[2*np.trace(a@b).real for b in s] for a in s])-1;G=np.array([[2*np.trace(a.conj()@b).real for b in s] for a in s])-1
k,g=np.linalg.eigvalsh(K/4)[::-1],np.linalg.eigvalsh(G/4);print('SWAP example: K',k.round(3),' G',g.round(3))
# 2. two different real Hamiltonians in a row break reversibility; a palindromic sequence restores it.
mix=np.eye(2)/2;S3=[pure(a) for a in(0,2*np.pi/3,4*np.pi/3)];A,B=sl.expm(-1j*u1(4)),sl.expm(-1j*ising(4))
run('two real Hamiltonians in a row',ad(B@A),ad(B@A),mix,S3,[1/3]*3,4);H=sl.expm(-.5j*u1(4));run('palindromic A/2 B A/2',ad(H@B@H),ad(H@B@H),mix,S3,[1/3]*3,4)
# 3. g(s) for a charge can be negative, so it is not literally a probability of leaving.
def gs(n,seed,T=60):
    r=np.random.default_rng(seed);c=np.array([bin(q).count('1') for q in range(2**n)]);H=np.zeros((2**n,)*2)
    for q in range(n+1):
        i=np.where(c==q)[0];M=r.normal(size=(len(i),)*2);H[np.ix_(i,i)]=(M+M.T)
    U=sl.expm(-1j*H);D=2**(n-1);R=np.kron(Z,np.eye(D))/(2*D);o=[]
    for _ in range(T):R=U@R@U.conj().T;o.append(np.trace(np.kron(Z,np.eye(D))@R).real);R=np.kron(mix,trA(R))
    return min(o)
for n in(3,4,5):m=[gs(n,q) for q in range(200)];print(f'random real U(1) Hamiltonians n={n}: share with a negative g(s) {np.mean(np.array(m)<-1e-6):.2f}, most negative {min(m):.3f}')
