# Memory made classical (measured) once every k contacts, white outputs.  Claim: returned to later blocks <= k/(k+1) * absorbed per block.
# absorbed A_k = 3k - sum of echoes inside the block; exact linear algebra on the memory.
import sys,numpy as np,scipy.linalg as sl
from echo import P,op,haar
import echo
def ratio(U,k,basis=None,T=4000):
    D=len(U)//2;B=np.eye(D) if basis is None else basis;I=np.eye(2)/2
    deph=lambda x:B@np.diag(np.diag(B.conj().T@x@B))@B.conj().T
    f=lambda M:(U@M@U.conj().T).reshape(2,D,2,D);inn=late=0
    for a in P:
        x=np.zeros((D,D),complex)
        for _ in range(k):                                            # one fully polarised block
            A,C=f(np.kron(a/2,np.eye(D)/D)),f(np.kron(I,x));inn+=np.einsum('aibi,ba->',A+C,a).real;x=np.einsum('aiaj->ij',A+C)
        x=deph(x)
        for s in range(T):                                            # later blocks, mixed inputs
            C=f(np.kron(I,x));late+=np.einsum('aibi,ba->',C,a).real;x=np.einsum('aiaj->ij',C)
            if (s+1)%k==0:
                x=deph(x)
                if abs(x).max()<1e-10:break
    return 3*k-inn,late
if __name__=='__main__':
    X,Y,Z=P;xy=lambda th:sl.expm(-1j*th*(np.kron(X,X)+np.kron(Y,Y))/2);ex=lambda th:sl.expm(-1j*th*sum(np.kron(p,p) for p in P)/2)
    print('sharpness, k=1, XX+YY contact with one hidden qubit measured along z:',' '.join(f'th={t}: {(lambda a,b:b/a)(*ratio(xy(t),1,T=40000)):.4f}' for t in(1.5,.8,.4,.2)))
    for k in(1,2,3,4,6,8):
        w=0;who=''
        for nm,U in [(f'{n} {t}',g(t)) for n,g in(('XY',xy),('Heis',ex)) for t in(.2,.5,.9,1.3)]+[(f'chain m={m} t={t}',sl.expm(-1j*t*sum(op(p,i,m+1)@op(p,i+1,m+1) for p in P for i in range(m)))) for m in(2,3) for t in(.3,.7)]:
            A,R=ratio(U,k);
            if R/A>w:w,who=R/A,nm
        for q in range(25):
            U=haar(4) if q%2 else sl.expm(1j*.4*(lambda M:M+M.conj().T)(echo.r.normal(size=(4,4))+1j*echo.r.normal(size=(4,4))));A,R=ratio(U,k,T=600)
            if R/A>w:w,who=R/A,'random'
        print(f'k={k}: largest returned/absorbed {w:.4f} ({who})  limit {k/(k+1):.4f}',flush=True)
