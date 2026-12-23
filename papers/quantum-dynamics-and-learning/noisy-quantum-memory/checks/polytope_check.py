"""Lemma S1: lattice points of F(y) of weight y-sum s_ij(e_i-e_j) must be as many as Gelfand-Tsetlin patterns of that weight."""
import itertools, sys
from collections import Counter
def paths(N):
    out=[]
    for i in range(1,N):
        for j in range(i+1,N+1):                      # from (i,i+1) to (j-1,j)
            def go(p,q,path):
                if (p,q)==(j-1,j): out.append((path,i,j)); return
                if q+1<=j: go(p,q+1,path+[(p,q+1)])
                if p+1<q and p+1<=j-1: go(p+1,q,path+[(p+1,q)])
            go(i,i+1,[(i,i+1)])
    return out
def ffl(y):
    N=len(y); R=[(i,j) for i in range(1,N) for j in range(i+1,N+1)]; C=[(set(p),y[i-1]-y[j-1]) for p,i,j in paths(N)]; W=Counter(); idx={r:k for k,r in enumerate(R)}; C=[([idx[r] for r in p],b) for p,b in C]
    last=[[c for c in C if max(c[0])==k] for k in range(len(R))]; bd=[y[i-1]-y[j-1] for i,j in R]
    def rec(k,s):
        if k==len(R):
            w=list(y)
            for (i,j),v in zip(R,s): w[i-1]-=v; w[j-1]+=v
            W[tuple(w)]+=1; return
        for v in range(bd[k]+1):
            s2=s+[v]
            if all(sum(s2[a] for a in p)<=b for p,b in last[k]): rec(k+1,s2)
    rec(0,[]); return W
def gt(y):
    W=Counter()
    def rec(row,w):
        if len(row)==1: W[tuple([row[0]]+w)]+=1; return
        for r in itertools.product(*[range(row[i+1],row[i]+1) for i in range(len(row)-1)]): rec(r,[sum(row)-sum(r)]+w)
    rec(tuple(y),[]); return W
bad=0
for y in [(1,0),(3,0),(2,1,0),(4,2,0),(5,1,0),(5,4,0),(3,2,1,0),(4,2,1,0),(4,4,1,0),(3,0,0,0),(5,3,1,0),(2,1,1,0,0),(3,2,1,0,0),(4,3,2,1,0),(2,2,1,1,0)]:
    a,b=ffl(y),gt(y); bad+=a!=b; print(y,'points',sum(a.values()),sum(b.values()),'weights equal:',a==b,flush=True)
print('mismatches:',bad)
