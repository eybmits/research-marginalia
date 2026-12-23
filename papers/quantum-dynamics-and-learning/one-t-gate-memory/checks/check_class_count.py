"""Proof of Lemma S4: classes of (permutation of m points, transposition) with a connected orbit graph, up to conjugation.
Their number is Euler's phi(m); compared here with a direct enumeration for m = 5..14."""
from math import gcd
phi=lambda m: sum(1 for i in range(1,m+1) if gcd(i,m)==1)
from itertools import combinations
def classes(m):
    """one or two cycles suffice; count by brute force over cycle types with <= 3 cycles, up to the centralizer via canonical data"""
    def conn(perm,e):
        adj={i:set() for i in range(m)}; a,b=e
        for _ in range(m*m):
            adj[a].add(b); adj[b].add(a); a,b=perm[a],perm[b]
        seen={0}; st=[0]
        while st:
            for v in adj[st.pop()]:
                if v not in seen: seen.add(v); st.append(v)
        return len(seen)==m
    cnt=0
    def parts(n,mx):
        if n==0: yield (); return
        for p in range(min(n,mx),0,-1):
            for r in parts(n-p,p): yield (p,)+r
    for ty in parts(m,m):
        if len(ty)>3: continue
        perm=[0]*m; st=0; cyc={}
        for ci,l in enumerate(ty):
            for i in range(l): perm[st+i]=st+(i+1)%l; cyc[st+i]=(ci,l,i)
            st+=l
        keys=set()
        for a,b in combinations(range(m),2):
            if not conn(perm,(a,b)): continue
            (ca,la,ia),(cb,lb,ib)=cyc[a],cyc[b]
            keys.add(("same",la,min((ia-ib)%la,(ib-ia)%la)) if ca==cb else ("two",)+tuple(sorted((la,lb))))
        cnt+=len(keys)
    return cnt
print("classes(m) == phi(m), m=5..14:",all(classes(m)==phi(m) for m in range(5,15)))
