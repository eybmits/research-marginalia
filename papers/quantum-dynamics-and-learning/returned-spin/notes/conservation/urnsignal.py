# Same device, same stored strength F=1: conserved (Z) input versus non-conserved (X) input. U=V SWAP, V random inside charge sectors. Signals of all later outputs.
import numpy as np
r=np.random.default_rng(5)
X=np.array([[0,1],[1,0.]]);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1])
for m in(4,6,8,10):
    D=2**m;p=np.array([bin(i).count('1') for i in range(D)]);res={'Z':[],'X':[]}
    for _ in range(40 if m<10 else 8):
        perm=np.empty(D,int);ph=np.exp(2j*np.pi*r.random(D))
        for k in range(m+1):i=np.where(p==k)[0];perm[i]=r.permutation(i)
        def V(M):N=np.empty_like(M);N[np.ix_(perm,perm)]=ph[:,None]*M*ph.conj();return N
        for nm,P in(('Z',Z),('X',X)):
            x=V(np.kron(P,np.eye(D//2)).astype(complex));F=(abs(x)**2).sum()/D;row=[]
            for s in range(2,7):
                B=x.reshape(2,D//2,2,D//2);red=np.einsum('aibi->ab',B)/D          # emitted qubit
                row.append([np.trace(Q@red).real for Q in(X,Y,Z)]);x=V(np.kron(np.eye(2)/2,np.einsum('aiaj->ij',B)))
            res[nm].append(row)
    a=np.array(res['Z']);b=np.array(res['X']);urn=np.array([(1-1/m)**(s-2)/m for s in range(2,7)])
    print(f'm={m}: F={F:.3f} | Z input, mean <Z> at s=2..6 {a[:,:,2].mean(0).round(3)}  urn {urn.round(3)} | X input, rms of any Pauli signal {np.sqrt((b**2).mean((0,2))).round(4)}',flush=True)
