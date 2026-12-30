# Claim (classical memory, any contact, any size, biased or not):  2 R <= (3-g0) + chi.
# g0 = same-contact echo Tr G(0); R = sum_{t>=1} Tr G(t); chi = 2 sum_{t>=1} sum_a <s_a(0) s_a(t)>_c of the outputs of a mixed stream. Same at each frequency.
# Exact evaluation: memory = classical label k; contact = Kraus operators K[k',e,k] (2x2) on the port.
import sys,numpy as np,scipy.optimize as so
P=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]],complex)
def kraus(v,D,E):                                                    # any real vector -> valid device
    A=(v[:len(v)//2]+1j*v[len(v)//2:]).reshape(D,2*D*E,2);K=[]
    for a in A:
        w,V=np.linalg.eigh(a.conj().T@a);K.append(a@(V/np.sqrt(w))@V.conj().T)
    return np.array(K).reshape(D,D,E,2,2)                            # [k,k',e,out,in]
def evaluate(K,w=0.):
    D=len(K);W=np.einsum('klexy,klexy->lk',K,K.conj()).real/2
    N=np.einsum('klexy,ayz,klexz->alk',K,P,K.conj()).real/2;Sg=np.einsum('axz,klezy,klexy->alk',P,K,K.conj()).real/2
    pi=np.linalg.lstsq(np.vstack([W-np.eye(D),np.ones(D)]),np.r_[np.zeros(D),1.],rcond=None)[0]
    g=np.einsum('axz,klezu,auv,klexv,k->',P,K,P,K.conj(),pi).real/2
    z=np.exp(1j*w);F=z*np.linalg.inv(np.eye(D)-z*(W-np.outer(pi,np.ones(D))))      # sum_{t>=1} z^t W^{t-1} on zero-sum vectors
    R=chi=0
    for a in range(3):
        o=Sg[a].sum(0);R+=o@F@(N[a]@pi);y=Sg[a]@pi;chi+=2*(o@F@(y-pi*y.sum())).real
    return g,R.real,chi
def excess(K,w=0.):g,R,c=evaluate(K,w);return 2*R-(3-g)-c
if __name__=='__main__':
    mode,D,E,seed=sys.argv[1],*map(int,sys.argv[2:5]);r=np.random.default_rng(seed);n=D*2*D*E*2*2
    if mode=='random':
        b=[-9,None]
        for _ in range(6000):
            v=r.normal(size=n)*np.exp(r.normal(size=n)*r.choice([0,1,2]));w=r.choice([0,r.uniform(0,np.pi)]);x=excess(kraus(v,D,E),w);b=max(b,[x,w],key=lambda q:q[0])
        print(f'random D={D} E={E}: 6000 devices, largest 2R-(3-g0)-chi = {b[0]:.4f} (must be <=0)',flush=True)
    elif mode=='ratio':                                               # how close to the limit 1/2 can a classical memory come?
        def f(v,w=0.):
            g,R,c=evaluate(kraus(v,D,E),w);return -(R-c/2)/(3-g+1e-9)+10*max(0,g-2.5)**2
        best=max((so.minimize(f,r.normal(size=n),method='L-BFGS-B',options=dict(maxiter=150)) for _ in range(int(sys.argv[5]))),key=lambda o:-o.fun);g,R,c=evaluate(kraus(best.x,D,E))
        print(f'ratio D={D} E={E}: best (R-chi/2)/(3-g0) = {(R-c/2)/(3-g):.4f} (limit 0.5); g0={g:.3f} R={R:.3f} chi={c:.3f}',flush=True)
    else:
        for w in(0.,1.3,np.pi):
            best=[-9]
            for _ in range(int(sys.argv[5])):
                o=so.minimize(lambda v:-excess(kraus(v,D,E),w),r.normal(size=n),method='L-BFGS-B',options=dict(maxiter=60))
                if -o.fun>best[0]:best=[-o.fun,*evaluate(kraus(o.x,D,E),w)]
            print(f'adversary D={D} E={E} freq={w:.2f}: largest excess {best[0]:.5f}; there g0={best[1]:.3f} R={best[2]:.3f} chi={best[3]:.3f}',flush=True)
