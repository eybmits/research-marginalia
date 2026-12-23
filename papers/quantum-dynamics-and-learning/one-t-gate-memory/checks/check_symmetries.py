"""Exact-circuit test (dense matrices, n<=5): dimension of the commutant of {g x g : g in <U,K>} for the T gate and for
phi = 1 rad, against the F2 prediction = number of orbits of <M,t_z> on Pauli vectors (valid when the orbits of z and k span).
usage: check_symmetries.py n draws seed"""
import sys, random, numpy as np
from f2 import *
n,draws,seed=map(int,sys.argv[1:4]); rng=random.Random(1000*n+seed); npr=np.random.default_rng(seed); S=Sp(n,rng); d=2**n
idx=np.arange(d); par=np.array([bin(i).count('1')&1 for i in range(d)])
def pauli(v):
    x=v&S.lo; zz=v>>n; P=np.zeros((d,d),complex); P[idx^x,idx]=1j**(bin(x&zz).count('1'))*(1-2.*par[idx&zz]); return P
def unitary(M,sg):
    psi=npr.normal(size=d)+1j*npr.normal(size=d)
    for i in range(n): psi=(psi+sg[n+i]*pauli(M[n+i])@psi)/2
    psi/=np.linalg.norm(psi); C=np.zeros((d,d),complex); C[:,0]=psi
    X=[sg[i]*pauli(M[i]) for i in range(n)]
    for b in range(1,d):
        i=b.bit_length()-1; C[:,b]=X[i]@C[:,b^(1<<i)]
    return C
def comm_dim(U,K,cap=4200):
    lam,uu=np.linalg.eig(U); uu,_=np.linalg.qr(uu); lam=np.diag(uu.conj().T@U@uu)
    if np.linalg.norm(uu@np.diag(lam)@uu.conj().T-U)>1e-7:
        from scipy.linalg import schur; Tt,uu=schur(U,output='complex'); lam=np.diag(Tt)
    ang=np.angle(np.outer(lam,lam).ravel()); order=np.argsort(ang); a=ang[order]; groups=[[order[0]]]
    for i in range(1,len(a)):
        if a[i]-a[i-1]<1e-8: groups[-1].append(order[i])
        else: groups.append([order[i]])
    if len(groups)>1 and a[0]+2*np.pi-a[-1]<1e-8: groups[0]+=groups.pop()
    E=np.array([(p,q) for g in groups for p in g for q in g]); N=len(E)
    if N>cap: return None
    p,q=E.T; kk=uu.conj().T@K@uu; A,B,C_,D=p//d,p%d,q//d,q%d
    W=kk[np.ix_(A,A)]*kk[np.ix_(B,B)]*kk[np.ix_(C_,C_)].T*kk[np.ix_(D,D)].T
    ev=np.linalg.eigvalsh((W+W.conj().T)/2); return int(np.sum(ev>1-1e-7))
if __name__=='__main__':
    x0=1<<n                      # z = Z on qubit 0 ; k = Z on last qubit
    z=x0; k=1<<(2*n-1); Tg=np.diag(np.where(idx&1,np.exp(1j*np.pi/4),1)); R1=np.diag(np.where(idx&1,np.exp(1j),1)); K=pauli(k)
    from collections import Counter
    tab=Counter(); bad=[]
    for t in range(draws):
        M=S.random_matrix(); Mi=S.inv(M); assert all(S.ap(Mi,M[j])==1<<j for j in range(2*n))
        C=unitary(M,[rng.choice((1,-1)) for _ in range(2*n)])
        if t<3:
            for j in range(2*n):
                Q=C@pauli(1<<j)@C.conj().T; assert min(np.linalg.norm(Q-pauli(M[j])),np.linalg.norm(Q+pauli(M[j])))<1e-9
        Wz=cyclic(S,M,z); Wk=cyclic(S,M,k); W=Span(); [W.add(v) for v in Wz.vecs()+Wk.vecs()]
        full=W.dim()==2*n; fail=all(not S.w(z,v) for v in Wk.vecs())
        orb=orbits(S,M,z); der=s_gate_derivable(S,M,Mi,z,k)[0]
        cT,c1=comm_dim(Tg@C,K),comm_dim(R1@C,K)
        key=(('cheap case (a)' if fail else 'spans' if full else 'does not span'),'S derivable' if der else 'not derivable',
             'phi=1: '+('?' if c1 is None else 'match' if c1==orb else 'differs'),'T: '+('?' if cT is None else 'match' if cT==orb else 'differs'))
        tab[key]+=1
        if not fail and full and (cT not in (orb,None) or c1 not in (orb,None)): bad.append((t,orb,c1,cT,der))
    print(f"n={n} draws={draws} seed={seed}"); [print('  ',v,k_) for k_,v in sorted(tab.items())]
    print('   mismatches in the predicted regime (draw, orbits, phi=1, T, derivable):',bad[:12],len(bad))
