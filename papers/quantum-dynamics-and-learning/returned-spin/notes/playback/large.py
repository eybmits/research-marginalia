# Exactly solvable diffusive reservoir, hundreds of qubits: free hopping + Z-dephasing. A Z input stays quadratic, so X=sum C_ab c+_a c_b
# and |X|^2 is proportional to |C|^2. One step: dephase (off-diagonal x f), hop u=exp(-i h t), dephase, delete row/column 0 (reset port).
import numpy as np,scipy.linalg as sl,sys
from count2 import N as weyl
def run(n,f,t,T,dis=0):
    h=np.diag(np.ones(n-1),1);h=h+h.T+np.diag(np.random.default_rng(1).uniform(-dis,dis,n));u=sl.expm(-1j*h*t);m=np.full((n,n),f);np.fill_diagonal(m,1.)
    C=np.zeros((n,n),complex);C[0,0]=1;F=[];H=[];V=[];g=[]
    for s in range(2*T):
        C=(u@(C*m)@u.conj().T)*m;g.append(C[0,0].real);C[0]=0;C[:,0]=0
        if s<T:F.append(np.linalg.norm(C)**2);H.append(np.linalg.norm(C.imag)**2)
        if s<T and T<=400:V.append(C.astype('c8').ravel())
    return np.array(F),np.array(H),np.array(g),(np.array(V) if V else None)
if __name__=='__main__':
    for n,f,t,T in((100,.7,1.,1500),(300,.7,1.,1500),(300,.95,1.,1500),(100,.7,1.,20000)):
        F,H,g,_=run(n,f,t,T);h=H/F;j=np.arange(1,T);b=(1-F[1:]/F[:-1])/(1-f*f);a=[k for k in(3,10,30,100,300,1000,5000,20000) if k<T]
        idn=abs(F-2*H-g[1:2*T:2]).max()
        print(f'n={n} f={f} T={T}: identity err {idn:.0e}, bound holds {bool((h[:-1]<=b+1e-10).all())} | age: hidden|bound|age x hidden ','  '.join(f'{k}: {h[k-1]:.4f}|{b[k-1]:.4f}|{k*h[k-1]:.2f}' for k in a),'| power of memory, ages 100-1000: %.3f'%(np.polyfit(np.log(np.arange(100,1001)),np.log(F[99:1000]),1)[0]),f'| sum g {g.sum():.4f}',flush=True)
    for n in(20,40,80,160):
        F,H,g,V=run(n,.7,1.,400);G=np.real(V@V.conj().T);G=G/G[0,0];w=np.linalg.eigvalsh(G)[::-1];A=G[299,299]*600**1.5
        c=[]
        for S in(1e2,1e4):
            k=int((w*S>1).sum());c.append('S=%.0e: %.2f (formula %.2f)'%(S,k+np.log(w[k-1]*S)/np.log(w[k-1]/w[k]),weyl(S,.5,400,A)))
        print(f'count, n={n}, ages<=400, A={A:.2f}:',' '.join(c),flush=True)
