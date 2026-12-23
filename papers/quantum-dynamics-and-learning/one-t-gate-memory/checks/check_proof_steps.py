"""Theorem S2(c): follow the proof step by step with explicit matrices: starting only from U = T C and K,
build the elements the proof claims lie in <U,K> and test every claim.   usage: check_proof_steps.py n draws seed"""
import sys, random, numpy as np
sys.argv=[sys.argv[0]]+sys.argv[1:]
from f2 import *
import check_symmetries as oc
n,d,S,rng=oc.n,oc.d,oc.S,oc.rng; draws=oc.draws
Td=np.where(oc.idx&1,np.exp(1j*np.pi/4),1); T=np.diag(Td); z=1<<n
def prop(A,B): return abs(abs(np.vdot(A,B))/d-1)<1e-9                # equal up to a phase (unitaries)
def is_pauli(q):
    x=int(np.argmax(abs(q[:,0])))
    if abs(abs(q[x,0])-1)>1e-8: return False
    ph=q[oc.idx^x,oc.idx]                      # entries <j^x|q|j>
    if np.abs(np.abs(ph)-1).max()>1e-8: return False
    sg=ph/ph[0]; zz=sum((1<<i) for i in range(n) if sg[1<<i].real<0)
    return np.allclose(sg,1-2.*oc.par[oc.idx&zz],atol=1e-8)
def rotP(P,th): return np.cos(th)*np.eye(d)+1j*np.sin(th)*P
st=dict(ok=0,failure_mode=0,isotropic=0); worst=1; smax=0
for t in range(draws):
    M=S.random_matrix(); Mi=S.inv(M); k=1<<(2*n-1) if t%2==0 else (rng.getrandbits(2*n) or 1)
    C=oc.unitary(M,[rng.choice((1,-1)) for _ in range(2*n)]); U=T@C; Ud=U.conj().T; K=oc.pauli(k)
    con=lambda g,j: (np.linalg.matrix_power(U,j)@g@np.linalg.matrix_power(Ud,j)) if j>=0 else (np.linalg.matrix_power(Ud,-j)@g@np.linalg.matrix_power(U,-j))
    Wk=cyclic(S,M,k)
    if all(not S.w(z,v) for v in Wk.vecs()): st['failure_mode']+=1; continue
    p=0;v=k
    while not S.w(z,v): v=S.ap(Mi,v); p+=1
    f=1;b=S.ap(M,k)
    while not S.w(z,b): b=S.ap(M,b); f+=1
    P=con(K,-p); R=con(K,f)
    assert prop(P,oc.pauli(v)), 'step1a'
    assert prop(R,T@oc.pauli(b)@T.conj().T), 'step1b'
    Z=P@R@P.conj().T@R.conj().T; assert prop(Z,oc.pauli(z)), 'step1c'
    s=1;a=S.ap(Mi,z); seq=[z,a]
    while not S.w(z,a) and s<=4*n: a=S.ap(Mi,a); s+=1; seq.append(a)
    if not S.w(z,a): st['isotropic']+=1; continue
    for j in range(s+1): assert prop(con(Z,-j),oc.pauli(seq[j])), 'step2'
    A=con(Z,0); B=con(Z,-s); smax=max(smax,s)
    g0=R; g1=con(B,-1); g=g1
    for j in range(1,s):
        g=con(g,-1)
        # stray factor S_{-1}?  'pure' = exact test that g S_{-(j+1)}^{+-1} is a Pauli up to phase; otherwise strip g1
        pure=lambda h,a_: any(is_pauli(h@rotP(oc.pauli(a_),e*np.pi/4)) for e in (1,-1))
        if not pure(g,seq[j+1]): g=g@g1.conj().T
        assert pure(g,seq[j+1]), 'step3'
    t3=g0@g@g0.conj().T@g.conj().T
    basis=np.stack([np.eye(d).ravel(),A.ravel(),B.ravel(),(A@B).ravel()],1)/np.sqrt(d)
    c=basis.conj().T@t3.ravel(); assert np.allclose(np.abs(c)/np.sqrt(d),.5), 'step4: not a 120 degree rotation in <A,B>'
    t3b=con(t3,-s)                                   # conjugated tetrahedral element
    # step 5: conjugated copy t3b; in each sector <A,B> x (45-degree rotated copy) is infinite: some product t3^a P t3b has an
    # SO(3) angle beta with 2cos(beta) not an algebraic integer.  2cos(beta) is read off tr over each sector via the spectrum.
    from fractions import Fraction
    found=False
    for x in (t3,t3@t3):
        for q in (np.eye(d),A,B,A@B):
            ev=np.linalg.eigvals(x@q@t3b); r=np.angle(ev[:,None]/ev[None,:]).ravel()/(2*np.pi)%1
            # infinite order in EVERY sector: each eigenvalue must have a partner with a non-root-of-unity ratio
            rr=np.unique(np.round(r,11)); badset=[v for v in rr if abs(float(Fraction(float(v)).limit_denominator(3000))-v)>1e-9]
            R_=(np.abs(r[:,None]-np.array(badset)[None,:]).min(1)<1e-10).reshape(d,d) if badset else np.zeros((d,d),bool)
            if R_.any(1).all(): found=True; break
        if found: break
    assert found, 'step5'
    # step 6: the conclusion itself (n<=3): everything commuting with g x g for g=U,K also commutes with T x T
    if d<=8:
        I=np.eye(d*d); UU=np.kron(U,U); KK=np.kron(K,K); TT=np.kron(Td,Td)
        L_=sum((np.kron(g,g.conj())+np.kron(g,g.conj()).conj().T) for g in (UU,KK))/4 if d<=4 else None
        if L_ is not None:
            w,v=np.linalg.eigh(L_); fx=v[:,w>1-1e-9]
            for c_ in fx.T:
                X=c_.reshape(d*d,d*d); assert np.linalg.norm(TT[:,None]*X*TT.conj()[None,:]-X)<1e-6, 'step6'
            st['step6']=st.get('step6',0)+1
    st['ok']+=1
print(f"n={n} draws={draws}: every step verified for {st['ok']} circuits; skipped as cheap: {st['failure_mode']} in case (a), {st['isotropic']} in case (b); largest s = {smax}; conclusion tested directly on {st.get('step6',0)}")
