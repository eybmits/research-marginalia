# Row-sum lemma: G_{MM'}=N^{loops}; sum_{M'} |G^-1 - N^-q| <= N^-q eta/(1-eta), eta=prod(1+2j/N)-1. And the COE moment formula itself (N=D+1), exactly for q=2 by sampling.
import numpy as np
def pairings(v):
    if not v:yield [];return
    for i in range(1,len(v)):
        for rest in pairings(v[1:i]+v[i+1:]):yield [(v[0],v[i])]+rest
def loops(a,b,n):
    A={};B={}
    for x,y in a:A[x]=y;A[y]=x
    for x,y in b:B[x]=y;B[y]=x
    s=set();c=0
    for v in range(n):
        if v in s:continue
        c+=1
        while v not in s:s.add(v);w=A[v];s.add(w);v=B[w]
    return c
for q in(2,3,4):
    P=list(pairings(list(range(2*q))));L=np.array([[loops(a,b,2*q) for b in P] for a in P])
    for N in(17,65):
        W=np.linalg.inv(float(N)**(L-q));eta=np.prod([1+2*j/N for j in range(q)])-1
        print(f'q={q} N={N}: row sum deviation {abs(W-np.eye(len(P))).sum(1).max():.5f} <= {eta/(1-eta):.5f}')
r=np.random.default_rng(1);D=5;s=np.zeros(3)
for _ in range(60000):
    q,t=np.linalg.qr(r.normal(size=(D,D))+1j*r.normal(size=(D,D)));V=q*(np.diag(t)/abs(np.diag(t)));W=V.T@V
    s+=[abs(W[0,1]*W[2,3])**2,(W[0,1]*W[2,3]*np.conj(W[0,2]*W[1,3])).real,0]
P=list(pairings(list(range(4))));L=np.array([[loops(a,b,4) for b in P] for a in P]);G=np.linalg.inv(float(D+1)**L)
print('COE moments D=5: sampled',(s[:2]/60000).round(5),'formula',G[0,:2].round(5))
