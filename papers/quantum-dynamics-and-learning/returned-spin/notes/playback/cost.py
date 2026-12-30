# Numerical checks for the cost theorems.
import numpy as np
r=np.random.default_rng(1)
def haarO(D):
    q,t=np.linalg.qr(r.normal(size=(D,D)));return q*np.sign(np.diag(t))
print('A. Memory-only test: chi^2 = E_O(1+f)^M-1, f=Tr(X O X O^T)/D, against the proven bound with |X|=1 (M copies, theta=M F/D)')
for D in(16,64,256):
    for F in(1.,.25):
        k=int(D*F/2)*2;X=np.zeros(D);X[:k//2]=1;X[k//2:k]=-1            # F=Tr X^2/D
        f=[]
        for _ in range(4000 if D<200 else 400):
            O=haarO(D);f.append((X[:,None]*O**2*X[None]).sum()/D)
        f=np.array(f);row=[]
        for th in(.06,.3,1.):
            M=th*D/F;c=4/(D-2);s=c*M*M*4/D**2;q=1-2*c*s;b=s*D*F*F/q if q>0 else np.inf   # |X|=1 here
            row.append(f'theta={th}: {np.mean((1+f)**M)-1:.4f} <= {np.expm1(b):.3g}')
        print(f' D={D} F={F}: D*std(f)/F={D*f.std()/F:.2f} |',' | '.join(row),flush=True)
print('B. Probe without reversibility: U=V SWAP, V=random permutation x random phases. F=1 for the last input, for every V.')
def run(V,z,m):                                                          # one run, memory starts maximally mixed; inputs z (pure states), returns emitted state
    D=2**m;L=len(z);A=np.eye(D,dtype=complex).reshape(1,D,D)/np.sqrt(D)    # emitted, memory, purifier
    for v in z:
        T=A.reshape(A.shape[0],2,D//2,D)                                  # swap: emit first memory qubit, load v
        B=np.einsum('eawp,b->eabwp',T,v).reshape(A.shape[0]*2,D,D)
        A=np.einsum('xy,eyp->exp',V,B)
    A=A.reshape(A.shape[0],-1);return A@A.conj().T
plus=np.ones(2)/2**.5
for m in(2,3,4,5,6):
    D=2**m;acc=0;n=3000;one=[]
    for _ in range(n):
        V=np.zeros((D,D),complex);V[r.permutation(D),np.arange(D)]=np.exp(2j*np.pi*r.random(D))
        s=run(V,[plus,plus],m);acc=acc+np.kron(s,s);one.append(abs(np.linalg.eigvalsh(s-np.eye(4)/4)).sum()/2)
    d=abs(np.linalg.eigvalsh(acc/n-np.eye(16)/16)).sum()/2
    print(f' D={D}: 2 runs x 2 steps (q=4): distance from a memoryless box {d:.4f}, x D = {d*D:.2f}  (bound n(n-1)/D={30/D:.2f}, sampling noise ~{4/np.sqrt(n)*np.mean(one):.4f})',flush=True)
print('C. The same amount of memory, F=1, with reversible and even dynamics U=O SWAP O^T: g(2)=')
for m in(3,6):
    D=2**m;O=haarO(D);Z=np.kron(np.diag([1,-1]),np.eye(D//2));x=O@Z@O.T;print('  D',D,'F',round(np.trace(x@x)/D,12),'g(2)',round(np.trace(Z@O.T@x@O)/D,12))
print('   reversible but complex, U=V SWAP V^T, V Haar unitary:')
for m in(3,5,7):
    D=2**m;Z=np.kron(np.diag([1,-1]),np.eye(D//2));o=[]
    for _ in range(20):
        q,t=np.linalg.qr(r.normal(size=(D,D))+1j*r.normal(size=(D,D)));V=q*(np.diag(t)/abs(np.diag(t)));x=V@Z@V.conj().T;W=V.T@x@V.conj();o.append((np.trace(Z@W).real/D,(abs(x.imag)**2).sum()/D))
    print('  D',D,'F 1  rms g(2) %.4f  hidden fraction %.3f'%(np.sqrt(np.mean([a*a for a,_ in o])),np.mean([b for _,b in o])))
print('D. Broken symmetry: |g(2j)-(F-2|x-|^2)| against 2 j delta sqrt(F), delta=||U-U^T||')
m=4;D=2**m;N=2*D
H=r.normal(size=(N,N));H=(H+H.T)/2/np.sqrt(N);K=r.normal(size=(N,N));K=1j*(K-K.T)/2/np.sqrt(N)
def ex(H,t):
    w,v=np.linalg.eigh(H);return (v*np.exp(-1j*t*w))@v.conj().T
Zp=np.diag([1.,-1.])
def step(U,M):return np.einsum('aiaj->ij',(U@M@U.conj().T).reshape(2,D,2,D))/1
for eps in(0,.003,.03,.3):
    U=ex(H+eps*K,.7);de=np.linalg.norm(U-U.T,2);out=[]
    x=step(U,np.kron(Zp,np.eye(D)))/2                                    # ||X||: rho=(1+X)/D
    for j in(1,2,3):
        F=np.trace(x@x).real/D;hid=(x.imag**2).sum()/D
        y=x
        for _ in range(j-1):y=step(U,np.kron(np.eye(2),y))/2
        g=np.trace(np.kron(Zp,np.eye(D))@(U@np.kron(np.eye(2),y)@U.conj().T)).real/(2*D)
        out.append(f'j={j}: {abs(g-F+2*hid):.1e} <= {2*j*de*np.sqrt(F):.1e}, F-g^2={F-g*g:.1e}')
        x=step(U,np.kron(np.eye(2),x))/2
    print(f' delta={de:.1e}',' | '.join(out))
