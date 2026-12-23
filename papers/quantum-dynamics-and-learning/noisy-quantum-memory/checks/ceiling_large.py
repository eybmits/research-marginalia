"""Theorem S12, long chains. Usage: ceiling_large.py qubits gamma a mu lambda (the paper uses 1 6 3 3)
Checked on the span of all Z_a and Z_a Z_b (this is where the inequality is tightest). Gate average done exactly:
a pair maps E+=(Z1+Z2)/sqrt2 and Z1Z2 to themselves, and (Z1-Z2)/sqrt2 to a uniform unit vector in span{(Z1-Z2),(XX+YY),(XY-YX)}/sqrt2 (second moment 1/3, kept as an inert label)."""
import sys, itertools, numpy as np
n=int(sys.argv[1]); gam,ga,mu,lam=map(float,sys.argv[2:6])
yi=lambda s,layer: s if (s%2==1)==(layer=='odd') else s-1
def form(items,layer,N):                       # items: {(string,label): vector}; string = tuple of (site,pauli)
    F=np.zeros((N,N)); A=np.zeros((N,N)); g={}
    for (st,lb),v in items.items():
        if not st: continue
        y=yi(st[0][0],layer)
        if y<1: continue
        o=np.outer(v,v); A+=o; F+=(mu*y*y+lam*y)*o
        if st[0][1]=='Z':
            Y=yi(st[1][0],layer) if len(st)>1 else None
            if Y is None or Y>y: g.setdefault((st[1:],lb,Y),[]).append((y,v))
    for (_,_,Y),L in g.items():
        ys=np.array([y for y,_ in L],float); V=np.array([v for _,v in L]); K=np.minimum.outer(ys,ys)-(np.outer(ys,ys)/Y if Y else 0); F+=ga*V.T@K@V
    return F,A
def apply(layer,inputs):
    N=len(inputs); out={}
    for k,S in enumerate(inputs):
        cont={}
        for s in S: cont.setdefault(yi(s,layer),[]).append(s)
        parts=[]
        for y,ss in sorted(cont.items()):
            if y+1>n: parts.append([(((ss[0],'Z'),),None,1.)]); continue
            if len(ss)==2: parts.append([(((y,'Z'),(y+1,'Z')),None,1.)]); continue
            e=1. if ss[0]==y else -1.; c=e/(2*3**.5)
            parts.append([(((y,'Z'),),None,.5),(((y+1,'Z'),),None,.5),(((y,'Z'),),(y,1),c),(((y+1,'Z'),),(y,1),-c),(((y,'X'),(y+1,'X')),(y,2),c),(((y,'Y'),(y+1,'Y')),(y,2),c),(((y,'X'),(y+1,'Y')),(y,3),c),(((y,'Y'),(y+1,'X')),(y,3),-c)])
        for combo in itertools.product(*parts):
            st=sum((q[0] for q in combo),()); lb=tuple(q[1] for q in combo if q[1]); out.setdefault((st,lb),np.zeros(N))[k]+=np.prod([q[2] for q in combo])
    return out
for layer,nxt,lo in (('odd','even',1),('even','odd',2)):
    I=[(a,) for a in range(lo,n+1)]+list(itertools.combinations(range(lo,n+1),2)); N=len(I)
    F0,A0=form({(tuple((s,'Z') for s in S),()):np.eye(N)[k] for k,S in enumerate(I)},layer,N); out=apply(layer,I)
    tot=sum(np.outer(v,v) for v in out.values()); assert np.allclose(tot,np.eye(N))
    F1,_=form(out,nxt,N); print(f'n={n} {layer:4s} layer, constants gamma={gam:.3f} a={ga} mu={mu:.3f} lam={lam}: smallest eigenvalue {np.linalg.eigvalsh(F0-gam*A0-F1)[0]:+.4f}')
