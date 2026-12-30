# Theorems B, C: averaged process (Choi matrix on inputs + emitted qubits) of one run of T steps against the ideal box.
# B: W=V^T V, V Haar (U=V SWAP V^T is exactly time-reversal symmetric, F=1); ideal box discards input, emits I/2.
# C: V=random permutation x phases inside each charge sector; ideal box = classical urn with m balls.
import numpy as np,itertools,sys
r=np.random.default_rng(int(sys.argv[3]) if len(sys.argv)>3 else 0)
def haar(D):
    q,t=np.linalg.qr(r.normal(size=(D,D))+1j*r.normal(size=(D,D)));return q*(np.diag(t)/abs(np.diag(t)))
def coe(m):V=haar(2**m);return V.T@V
def sector(m):
    D=2**m;p=np.array([bin(i).count('1') for i in range(D)]);V=np.zeros((D,D),complex)
    for k in range(m+1):i=np.where(p==k)[0];V[r.permutation(i),i]=np.exp(2j*np.pi*r.random(len(i)))
    return V
def choi(W,m,T):
    D=2**m;A=np.eye(D,dtype=complex).reshape(1,D,D)/np.sqrt(D)              # (refs+emitted, memory, purifier)
    for _ in range(T):
        k=len(A);X=A.reshape(k,2,D//2,D);B=np.einsum('eawp,zy->eazywp',X,np.eye(2)/2**.5).reshape(k*4,D,D);A=np.einsum('xy,eyp->exp',W,B)
    A=A.reshape(len(A),-1);return A@A.conj().T                                 # order: (emit,ref) per step
def urn(m,T):
    P={(k,()):np.math.comb(m,k)/2**m if hasattr(np,'math') else __import__('math').comb(m,k)/2**m for k in range(m+1)}
    for _ in range(T):
        Q={}
        for (k,h),p in P.items():
            for e in(0,1):
                pe=k/m if e else 1-k/m
                for z in(0,1):
                    key=(k-e+z,h+(e,z));Q[key]=Q.get(key,0)+p*pe/2
        P=Q
    d=np.zeros(4**T)
    for (k,h),p in P.items():d[int(''.join(map(str,h)),2)]+=p
    return np.diag(d)
kind=sys.argv[1];T=int(sys.argv[2])
for m in((3,4,5,6) if kind=='B' else (4,6,8) if T<3 else (4,6)):
    n=1200 if m<6 else 500 if m<8 else 120;gen,ideal=(coe,np.eye(4**T)/4**T) if kind=='B' else (sector,urn(m,T));a=[0,0]
    for i in range(n):a[i%2]=a[i%2]+choi(gen(m),m,T)/(n//2)
    d=[x-ideal for x in a];hs=np.trace(d[0]@d[1]).real;full=abs(np.linalg.eigvalsh((d[0]+d[1])/2)).sum()/2
    e=np.trace(d[0]@d[0]).real
    print(f'{kind} T={T} m={m}: trace distance <= {full:.4f} (includes sampling noise); noise-free upper estimate sqrt(dim*Tr D1 D2)/2 = {np.sqrt(max(hs,0)*4**T)/2:.4f};  4T^2/D={4*T*T/2**m:.3f}',flush=True)
