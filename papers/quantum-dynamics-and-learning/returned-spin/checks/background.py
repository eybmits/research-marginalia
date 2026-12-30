# Is the memory of Fig. 2 also visible to a one-delay test if the background spins are |0> instead of random?
# Smallest eigenvalue of the partially transposed Choi state of the channel input j -> output j+t. Negative = not entanglement breaking.
import numpy as np
from data import heis,I2
Z0=np.diag([1.,0.])
def minpt(U,bg,T=12,burn=400,g=0.):
    from data import depol
    D=len(U)//2;m=int(np.log2(D));f=lambda M:(U@M@U.conj().T).reshape(2,D,2,D);mem=lambda R:(lambda x:depol(x,g,m) if g else x)(np.einsum('aiaj->ij',R))
    rho=np.eye(D)/D
    for _ in range(burn):rho=mem(f(np.kron(bg,rho)))
    E=[[np.eye(2)[:,[i]]@np.eye(2)[[j]] for j in(0,1)] for i in(0,1)];x=[[mem(f(np.kron(E[i][j],rho))) for j in(0,1)] for i in(0,1)];best=9
    for t in range(1,T+1):
        o=[[f(np.kron(bg,x[i][j])) for j in(0,1)] for i in(0,1)]
        C=np.block([[np.einsum('aibi->ab',o[i][j]) for j in(0,1)] for i in(0,1)])/2;pt=C.reshape(2,2,2,2).transpose(2,1,0,3).reshape(4,4);e=np.linalg.eigvalsh(pt)[0]
        if e<best:best,bt=e,t
        x=[[mem(o[i][j]) for j in(0,1)] for i in(0,1)]
    return best,bt
if __name__=='__main__':
    U=heis(4,.8)
    for g in(0,.01,.02,.05):print(f'noise {g}: random background min PT {minpt(U,I2,g=g)[0]:+.3f}; |0> background {minpt(U,Z0,g=g)[0]:+.3f} at delay {minpt(U,Z0,g=g)[1]}',flush=True)
