# Numbers behind the figures and the experiment estimate of the Letter. Writes records/data.json
import sys,json,numpy as np,scipy.linalg as sl
from echo import P,op
I2=np.eye(2)/2
def heis(m,t):return sl.expm(-1j*t*sum(op(p,i,m+1)@op(p,i+1,m+1) for p in P for i in range(m)))
def depol(x,g,m):                                                     # each hidden spin replaced by a mixed one with probability g
    for q in range(m):
        y=x.reshape(2**q,2,2**(m-q-1),2**q,2,2**(m-q-1));x=(1-g)*x+g*np.einsum('abcd,xy->axbcyd',np.einsum('aibcid->abcd',y),I2).reshape(x.shape)
    return x
def depol_runs(x,g,m):                                                # same noise, for a batch of memory states
    for q in range(m):
        a,b=2**q,2**(m-q-1);y=x.reshape(-1,a,2,b,a,2,b);x=(1-g)*x+g*np.einsum('nabcd,xy->naxbcyd',np.einsum('naibcid->nabcd',y),I2).reshape(x.shape)
    return x
def echoes(U,T,cut=0,g=0.):                                           # TrG(0), TrG(t), ||G(t)||_1; cut: memory measured in z after every contact
    D=len(U)//2;m=int(np.log2(D));f=lambda M:(U@M@U.conj().T).reshape(2,D,2,D)
    def after(R):
        x=np.einsum('aiaj->ij',R);x=np.diag(np.diag(x)) if cut else x;return depol(x,g,m) if g else x
    g0=0;G=np.zeros((T,3,3))
    for a in range(3):
        R=f(np.kron(P[a]/2,np.eye(D)/D));g0+=np.einsum('aibi,ba->',R,P[a]).real;x=after(R)
        for t in range(T):
            R=f(np.kron(I2,x));o=np.einsum('aibi->ab',R);G[t,a]=[np.trace(o@p).real for p in P];x=after(R)
    return g0,np.trace(G,axis1=1,axis2=2),np.array([np.linalg.svd(q,compute_uv=False).sum() for q in G])
def certified(g0,g):                                                  # largest k with: every block length b<=k is excluded
    R=g.sum();lam=3-g0-R;c=3-g0-np.r_[0,np.cumsum(g)];A=np.cumsum(c);b=np.arange(1,len(A)+1);bad=np.where(A<=b*(b+1)*lam)[0]
    return int(b[bad[0]]-1) if len(bad) else len(A)
# Simulated experiment: stream of L qubits, random input signs, all outputs measured along one axis; memory m spins.
def experiment(m,t,L,N,g=.01,flip=.01,seed=0,cut=False):
    r=np.random.default_rng(seed);U=heis(m,t);D=2**m;w=[]
    for a in range(3):
        v,B=np.linalg.eigh(P[a]);eta=r.choice([-1,1],size=(N,L));sg=np.zeros((N,L));rho=np.broadcast_to(np.eye(D)/D,(N,D,D)).astype(complex)
        pr=[np.outer(B[:,0],B[:,0].conj()),np.outer(B[:,1],B[:,1].conj())];K=[[np.einsum('a,aicj,c->ij',B[:,o].conj(),U.reshape(2,D,2,D),B[:,i]) for i in(0,1)] for o in(0,1)];K=np.array(K)
        for j in range(L):
            Kj=K[:,(eta[:,j]+1)//2]                                   # [out,run,i,j]
            y=Kj@rho[None]@np.conj(np.swapaxes(Kj,-1,-2));p1=np.einsum('rii->r',y[1]).real;o=(r.random(N)<p1).astype(int)
            rho=y[o,np.arange(N)]/np.where(o,p1,1-p1)[:,None,None]
            if cut:rho=np.einsum('rii,ij->rij',rho,np.eye(D))
            if g:rho=depol_runs(rho,g,m)
            sg[:,j]=(2*o-1)*np.where(r.random(N)<flip,-1,1)
        c=np.cumsum(eta,1)-eta;w.append(2*(c*sg).sum(1)+(eta*sg).sum(1)-L-(sg.sum(1)**2-L))
    w=np.array(w)/L                                                       # (1/L) sum_a [2 sum_{i<j} eta_i s_j + sum_j eta_j s_j - (sum s_j)^2]
    return w.mean(1).sum(),np.sqrt((w.var(1)/N).sum())
if __name__=='__main__':
    out={}
    X,Y,Z=P;xy=lambda t:sl.expm(-1j*t*(np.kron(X,X)+np.kron(Y,Y))/2);ex=lambda t:sl.expm(-1j*t*sum(np.kron(p,p) for p in P)/2)
    th=np.linspace(.08,np.pi/2,40);fr=lambda U,c,T:(lambda r:r[1].sum()/(3-r[0]))(echoes(U,T,c))
    out['theta']=th.tolist();out['q']=[fr(ex(t),0,3000) for t in th];out['c_xy']=[fr(xy(t),1,3000) for t in th];out['c_ex']=[fr(ex(t),1,3000) for t in th]
    U=heis(4,.8);T=400;q=echoes(U,T);c=echoes(U,T,1);out['chain']=dict(g0=q[0],g=q[1].tolist(),nn=q[2].tolist(),g_c=c[1].tolist(),g0_c=c[0])
    print('chain m=4 t=.8: g0 %.3f, max single-delay norm %.3f, returned/absorbed quantum %.4f, measured memory %.4f'%(q[0],q[2].max(),q[1].sum()/(3-q[0]),c[1].sum()/(3-c[0])))
    gam=np.geomspace(1e-5,.3,16);out['gamma']=gam.tolist();out['cert']=[];out['frac']=[]
    for g in gam:
        e=echoes(U,T,0,g);out['cert'].append(certified(e[0],e[1]));out['frac'].append(e[1].sum()/(3-e[0]))
    print('certified k vs noise',[(float('%.1e'%a),b,round(f,3)) for a,b,f in zip(gam,out['cert'],out['frac'])])
    out['exp']=[]
    for m,t,L,N in((1,.45,40,300),(1,.45,40,1000),(2,.7,60,1000),(3,.8,80,1000)):
        a,b=experiment(m,t,L,N),experiment(m,t,L,N,cut=True,seed=1);out['exp'].append([m,t,L,N,*a,*b]);print(f'experiment m={m} t={t} L={L} runs/axis={N}, 1% memory noise, 1% readout error: W={a[0]:.3f}+-{a[1]:.3f} ({a[0]/a[1]:.1f} sigma); measured memory W={b[0]:.3f}+-{b[1]:.3f}',flush=True)
    json.dump(out,open('records/data.json','w'))
