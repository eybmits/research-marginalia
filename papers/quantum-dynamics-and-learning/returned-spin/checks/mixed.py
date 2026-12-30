# Well-mixed environment: each passing spin swaps with a randomly chosen one of m hidden spins; hidden spins depolarise (prob. gamma) per contact.
# Claims: (1) R/A = p(1-g)/(1-(1-g)(1-p)), p=1/m, so the half law detects quantum memory for g < 1/(m+1).
#  (2) channel input j -> output j+t is entanglement breaking for EVERY state of the other inputs iff nu(nu+2(1-nu-w)) >= 4w^2, nu=1-R/A, w=(1-g)/m at t=1 (worst delay).
import numpy as np,scipy.optimize as so
from data import depol,I2,P
r=np.random.default_rng(4);SW=np.eye(4)[[0,2,1,3]]
def swaps(m):
    out=[]
    for q in range(m):
        perm=np.arange(2**(m+1)).reshape((2,)*(m+1)).swapaxes(0,q+1).reshape(-1);out.append(np.eye(2**(m+1))[perm])
    return out
def step(rho,M,S,m,g):                                                 # returns joint (port,mem) average state and next memory
    J=sum(s@np.kron(M,rho)@s.T for s in S)/m;D=2**m;J=J.reshape(2,D,2,D);return np.einsum('aibi->ab',J),depol(np.einsum('aiaj->ij',J),g,m)
def ratio(m,g,T=400):
    S=swaps(m);D=2**m;A=R=0;a=P[2];o,x=step(np.eye(D)/D,a/2,S,m,g);A=1-np.trace(o@a).real
    for _ in range(T):o,x=step(x,I2,S,m,g);R+=np.trace(o@a).real
    return R/A
def minpt(m,g,before,between):
    S=swaps(m);D=2**m;rho=np.eye(D)/D
    for b in before:rho=step(rho,b,S,m,g)[1]
    E=np.eye(2);x=[[step(rho,np.outer(E[i],E[j]),S,m,g)[1] for j in(0,1)] for i in(0,1)]
    for b in between[:-1]:x=[[step(x[i][j],b,S,m,g)[1] for j in(0,1)] for i in(0,1)]
    C=np.block([[step(x[i][j],between[-1],S,m,g)[0] for j in(0,1)] for i in(0,1)])/2
    return np.linalg.eigvalsh(C.reshape(2,2,2,2).transpose(2,1,0,3).reshape(4,4))[0]
def params(m,g):
    p=1/m;return 1-p*(1-g)/(1-(1-g)*(1-p)),(1-g)/m
def hidden(m):                                                         # smallest noise above which every single delay is entanglement breaking
    f=lambda g:(lambda n,w:n*(n+2*(1-n-w))-4*w*w)(*params(m,g));return so.brentq(f,1e-12,.9)
if __name__=='__main__':
    for m,g in((2,.05),(3,.1),(4,.03)):print(f'm={m} g={g}: R/A simulated {ratio(m,g):.6f}  formula {1-params(m,g)[0]:.6f}')
    Z=np.diag([1.,0.])
    for m in(2,3,4):
        g=hidden(m);v=[minpt(m,g*f,[Z]*150,[Z]) for f in(.8,1,1.2)];print(f'm={m}: threshold g={g:.5f}; min PT eigenvalue with |0> others at 0.8, 1, 1.2 x threshold: '+' '.join(f'{x:+.2e}' for x in v))
    def pure():
        v=r.normal(size=2)+1j*r.normal(size=2);v/=np.linalg.norm(v);return np.outer(v,v.conj())
    for m in(2,3):
        g=1.02*hidden(m);b=min(minpt(m,g,[pure() for _ in range(40)] if r.random()<.5 else [(lambda q:q)(Z)]*60,[pure() if r.random()<.5 else Z for _ in range(int(r.integers(1,4)))]) for _ in range(250));print(f'm={m}: 250 random product backgrounds and delays just above threshold: smallest PT eigenvalue {b:+.2e} (claim >=0)')
    for m in(2,3,5,10,20,50,100):h=hidden(m);print(f'm={m}: hidden from single delays above g={h:.2e} (2/m^3={2/m**3:.1e}); half law detects below {1/(m+1):.2e}; window factor {1/(m+1)/h:.1f}')
