# Finite coupling: does the shortfall come from truncation, bath size or coupling? Prints energy still in the bath at the end too.
import numpy as np,scipy.linalg as sl,sys
X=np.array([[0,1],[1,0.]]);Z=np.diag([1.,-1])
def op(A,i,n):return np.kron(np.kron(np.eye(2**i),A),np.eye(2**(n-i-1)))
def run(m,b,lam,t,S,w=2.):
    HB=sum(op(Z,i,m)@op(Z,i+1,m) for i in range(m-1))+sum(1.05*op(X,i,m)+.5*op(Z,i,m) for i in range(m));eB,Q=np.linalg.eigh(HB);D=2**m;eP=np.array([w/2,-w/2])
    th=lambda e:np.exp(-b*e)/np.exp(-b*e).sum();v=lambda e,p:p@e**2-(p@e)**2;pP,pB=th(eP),th(eB)
    H=np.kron(np.diag(eP),np.eye(D))+np.kron(np.eye(2),HB)+lam*np.kron(X,op(X,0,m));U=sl.expm(-1j*t*H);U=U.reshape(2,D,2,D);K=[[U[a,:,c,:] for c in(0,1)] for a in(0,1)]
    def out(x,p):return [sum(p[c]*K[a][c]@x@K[a][c].conj().T for c in(0,1)) for a in(0,1)]   # port-diagonal input and output are enough
    x=Q@np.diag(pB)@Q.T+0j
    if b:
        for _ in range(S):x=sum(out(x,pP))
    dp=np.array([1.,0])-pP;y=x;p=dp;g=[]
    for s in range(S):
        o=out(y,p);g.append(sum(eP[a]*np.trace(o[a]).real for a in(0,1)));y=sum(o);p=pP
    g=np.array(g)/(eP@dp);C=v(eB,pB)/v(eP,pP);left=np.trace(HB@y).real/(eP@dp)
    print(f'm={m} beta={b} lam={lam} t={t} steps={S}: C_B/C_P={C:.1f}  probe estimate/true={(np.arange(S)*g).sum()/C:.3f}  returned={g.sum():.4f}  still in bath={left:.4f}',flush=True)
for a in sys.argv[1:]:
    m,b,l,t,S=a.split(',');run(int(m),float(b),float(l),float(t),int(S))
