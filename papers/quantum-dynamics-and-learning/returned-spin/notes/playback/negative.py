# Sign test.  Under detailed balance (Theorem 2) g(2j)=|x+|^2-|x-|^2 and the playback matrix G=K-2<J,J>.
# If the hidden memory is classical (stays diagonal in the basis where the dynamics is real), J=0, so g(2j)>=0 and G is positive, for ANY memory size.
# Example: one hidden qubit that precesses, U=R^(1/2) PSWAP R^(1/2), R=exp(-i w X), partial swap angle a; optional complete Z-dephasing of the memory.
import numpy as np,scipy.linalg as sl
from check import X,Y,Z,I2,trA
SW=(np.kron(I2,I2)+np.kron(X,X)+np.kron(Y,Y)+np.kron(Z,Z)).real/2
def g(w,a,deph,T=12):
    h=np.kron(I2,sl.expm(-.5j*w*X));U=h@sl.expm(-1j*a*SW)@h;m=np.kron(np.ones((2,2)),np.array([[1,deph],[deph,1]]));x=np.kron(Z,I2)/4;o=[]
    for _ in range(T):y=(U@(x*m)@U.conj().T)*m;o.append(np.trace(np.kron(Z,I2)@y).real);x=np.kron(I2/2,trA(y))
    return np.array(o)
for d in(1.,.5,0.):print(f'coherence kept {d}: g(2j), j=1..6 =',g(.35,.5,d)[1::2].round(4))
# random classical hidden memories in detailed balance (reversible Markov, 2 inputs, k states): smallest eigenvalue of the centred playback matrix, histories of length 2
import itertools
r=np.random.default_rng(0);mn=1
for _ in range(300):
    k=r.integers(2,7);W=r.random((2*k,2*k))**3;W=W+W.T                       # symmetric weights -> reversible joint step on port x memory, uniform port
    for _ in range(3000):                                                     # symmetric Sinkhorn: doubly stochastic symmetric
        s=W.sum(1);W=W/np.sqrt(np.outer(s,s))
        if abs(W.sum(1)-1).max()<1e-13:break
    M=W.reshape(2,k,2,k);E=[[M[v,:,u,:] for u in(0,1)] for v in(0,1)];pi=np.ones(k)/k;st={}
    for u in itertools.product((0,1),repeat=2):
        q=pi
        for c in reversed(u):q=E[0][c]@q+E[1][c]@q
        st[u]=q
    H=list(st);G=np.array([[4*sum((1/4)*(E[b[1]][a2]@(E[b[0]][a1]@st[c])).sum() for a1 in(0,1) for a2 in(0,1)) for c in H] for b in H])-1
    mn=min(mn,np.linalg.eigvalsh((G+G.T)/2)[0]);assert abs(G-G.T).max()<1e-9
print('300 random classical reversible memories (2-6 states): most negative eigenvalue',f'{mn:.1e}')
