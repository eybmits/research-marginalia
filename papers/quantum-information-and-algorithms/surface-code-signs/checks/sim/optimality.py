"""Independent exact-integer checks of the weak angle coefficients.
The pure case uses single-site slope one. Mixed slopes are encoded as ints
to avoid floating-point issues. Leading likelihoods govern Pauli decoding.
"""
from collections import defaultdict, Counter
from itertools import combinations,groupby
from math import comb
from surface import Surface
from protected import frame

def pure_coefficient(d):
    # Word of length d+2 with (d+1)/2 entries of color zero.
    c=0
    for A in combinations(range(d+2),(d+1)//2):
        # The unique backwards step is in one of positions 3,...,d.
        c+=sum(len(list(g))%2 for color,g in groupby(i in A for i in range(2,d)))
    return c

def brute(s,phi,theta,protected,cap):
    # Enumerate subsets by fault number, sum signed integer weights, retain
    # smallest nonzero term per output. Only use this for leading orders
    # where cancellations at lower degrees cannot mix with higher terms.
    edges=s.effective(phi,theta,frame(s) if protected else None)
    if not protected and theta and cap>3: raise ValueError("use normal form")
    keep={m:a for m,a in edges.items() if a}
    terms={}
    for l in range(cap+1):
        a=defaultdict(int)
        for subset in combinations(keep,l):
            x=0;z=1
            for m in subset:
                x^=m;z*=keep[m]
            a[x]+=z
        for x,z in a.items():
            if z and x not in terms:
                terms[x]=(l,z)
    c=Counter()
    for x,(a,u) in terms.items():
        if x>=s.L or x^s.L not in terms:continue
        b,v=terms[x^s.L]
        c[max(a,b)]+= (u*u if a>b else v*v if b>a else min(u*u,v*v))
    return c

def main():
    print("Pure Z, integer subset weights. Columns d ordinary protected formula")
    for d in [3,5,7,9,11,13,15]:
        h=(d+1)//2
        if d<=7:
            s=Surface(d)
            raw=brute(s,1,0,False,h)
            pro=brute(s,1,0,True,h+1)
            assert pro==Counter({h+1:pure_coefficient(d)})
            print(d,raw[h],pro[h+1],pure_coefficient(d))
        else:
            print(d,"- -",pure_coefficient(d))
    print("Mixed Z and ZZ, unit phi:theta=7:10. d, ordinary, protected, formula")
    for k in [1,2,3]:
        d=4*k-1
        s=Surface(d)
        p=brute(s,7,10,True,k)
        expected=comb(2*k,k)*49*100**(k-1)
        assert p==Counter({k:expected})
        raw=brute(s,7,10,False,k)[k] if k<=3 else None
        print(d,raw,expected,p[k],raw/expected if raw is not None else '-')
if __name__=="__main__":main()
