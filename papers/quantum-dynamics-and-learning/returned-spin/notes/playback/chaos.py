# Noiseless reservoirs that are chaotic but have no conserved charge besides energy spread over all qubits: random real H and random real-symmetric U=V^T V (COE).
import numpy as np,scipy.linalg as sl
from check import Z,trA
for n in(5,6,7,8):
    for kind in('random real H','COE unitary'):
        h=[]
        for seed in range(4):
            r=np.random.default_rng(seed);N=2**n
            if kind[0]=='r':R=r.normal(size=(N,N));w,V=np.linalg.eigh((R+R.T)/np.sqrt(N));U=(V*np.exp(-1j*w))@V.T
            else:Q,T=np.linalg.qr(r.normal(size=(N,N))+1j*r.normal(size=(N,N)));Q=Q*(np.diag(T)/abs(np.diag(T)));U=Q.T@Q
            x=trA(U@np.kron(Z,np.eye(N//2))@U.conj().T)/N;o=[]
            for _ in range(20):o.append(np.linalg.norm(x.imag)**2/np.linalg.norm(x)**2);x=trA(U@np.kron(np.eye(2)/2,x)@U.conj().T);x/=np.linalg.norm(x)
            h.append(o)
        h=np.mean(h,0);print(f'{kind} n={n}: hidden fraction at ages 2,5,10,20:',h[[1,4,9,19]].round(3),flush=True)
