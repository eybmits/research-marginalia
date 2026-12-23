"""Numerical checks of the fidelity bounds.
(1) F <= (2^m M_k)^{1/k}: Haar ensemble of N states in C^d, codebooks optimised by alternating maximisation (k-means for states).
(2) closed form  max_k [log2 binom(h+k-1,k) - k log2(1/F)] >= h log2 1/(1-F) - log2[(4/3)(4 sigma+1)], sigma = sqrt(hF)/(1-F).
(3) random codebook reaches fidelity F with (d-1) log2 1/(1-F) + log2 ln(1/delta) bits.
(4) numbers quoted in the Letter."""
import numpy as np
from math import lgamma, log, log2, sqrt, exp
rng=np.random.default_rng(3)
def haar(N,d):
    g=rng.normal(size=(N,d))+1j*rng.normal(size=(N,d)); return g/np.linalg.norm(g,axis=1)[:,None]
lb=lambda h,k:(lgamma(h+k)-lgamma(k+1)-lgamma(h))/log(2)
def B(h,F,kmax=None):
    kmax=kmax or int(4*h*F/(1-F)+40); return max(lb(h,k)-k*log2(1/F) for k in range(0,kmax))
def closed(h,F): s=sqrt(h*F)/(1-F); return h*log2(1/(1-F))-log2(4/3*(4*s+1))
print("(1) optimised codebooks on Haar states: bits m, best mean fidelity on a fresh sample, bits required by the bound")
for d in (2,3,4):
    for m in (1,3,5,7):
        X=haar(20000,d); C=haar(2**m,d)
        for _ in range(40):
            a=np.argmax(abs(X@C.conj().T),axis=1)
            for w in range(2**m):
                S=X[a==w]
                if len(S): C[w]=np.linalg.eigh(S.T@S.conj())[1][:,-1]
        Y=haar(100000,d); F=np.mean(np.max(abs(Y@C.conj().T)**2,axis=1)); b=B(d,F)
        print(f"  d={d} m={m}: F={F:.4f}  bound {b:.2f}  {'ok' if b<=m+1e-9 else 'VIOLATED'}")
bad=0
for h in (1,2,4,8,16,64,256,1024):
    for F in (.01,.05,.1,.3,.5,.7,.9): bad+=closed(h,F)>B(h,F)+1e-9
print("(2) closed form above exact maximum:",bad,"times;  h=1024 F=.5: exact",round(B(1024,.5),2),"closed",round(closed(1024,.5),2),"h log2 1/(1-F) = 1024")
for d,F in ((4,.7),(8,.5)):
    N=int(np.ceil(log(d*4)/(1-F)**(d-1))); X=haar(400,d); f=[np.max(abs(X@haar(N,d).conj().T)**2,axis=1) for _ in range(20)]
    print(f"(3) d={d} F={F}: {log2(N):.2f} bits, fraction of states with fidelity >= F: {np.mean(np.array(f)>=F):.3f} (promised {1-1/(4*d):.3f}), mean fidelity {np.mean(f):.3f}")
c=lambda S:S-log(1+S)
for n,N in ((60,54),(60,60),(20,14),(30,24)):
    for S in (.5,1):
        F=c(S)/(n*log(2)); print(f"(4) n={n} n'={N} S={S}: F>={F:.5f}; SO {closed(2.**(N-1),F):.4e} bits, SU {closed(2.**N,F):.4e};  0.0984*2^n'/n={.0984*2.**N/n:.3e}")
    print(f"     F=1/2: SO {closed(2.**(N-1),.5):.5e}, SU {closed(2.**N,.5):.5e}")
