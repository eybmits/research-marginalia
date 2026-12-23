"""Proposition S5 (first-moment version of Theorem 4), exact fractions. F(t)=E(T-t)_+ against the pure pair S_t^N/(N-1), S_t=(1-t)(N-1)/N.
Finds the last t where F exceeds the pure value (t_c), and hill-climbs to make t_c as large as possible.
Also checks the proof ingredient 'e_p(t) = -(1-t) Psi_p'/Psi_p is nondecreasing' for p=2 and p=1. Usage: crossing_exact.py N seconds seed"""
import sys, random, itertools, math, time
from fractions import Fraction as F
from decimal import Decimal as Q, getcontext
getcontext().prec=60; N=int(sys.argv[1]); secs=float(sys.argv[2]); random.seed(int(sys.argv[3])); D=N*(N-1)//2
def sg(p): return (-1)**sum(p[i]>p[j] for i in range(N) for j in range(i+1,N))
P=[(p,sg(p)) for p in itertools.permutations(range(N))]; pf=math.prod(math.factorial(p) for p in range(1,N))
V=lambda v: math.prod(v[i]-v[j] for i in range(N) for j in range(i+1,N))
def cen(v): S=sum(v); return [N*a-S for a in v]
class Pair:
    def __init__(s,x,y):
        x,y=cen(x),cen(y); s.R=(Q(sum(a*a for a in x))*Q(sum(a*a for a in y))).sqrt(); s.R0=F(s.R); s.V=V(x)*V(y); s.A=[(sum(x[i]*y[p[i]] for i in range(N)),g) for p,g in P]; s.tm=F(sum(a*b for a,b in zip(x,y)))/s.R0
    def psi(s,p,t):                                        # E(T-t)_+^p, T normalised
        tt=t*s.R0; L=F(math.factorial(p)*pf,s.V*math.factorial(D+p))*sum(g*(a-tt)**(D+p) for a,g in s.A if a>tt); return L/s.R0**p
    def ratio(s,t): return s.psi(1,t)*(N-1)/((1-t)*F(N-1,N))**N
    def tc(s,lo=F(-1,N-1),hi=None,n=14):                   # single crossing: ratio>=1 left of t_c, <1 right of it
        hi=min(s.tm,F(1)) if hi is None else hi; lo=F(lo); hi=F(hi)
        for _ in range(n):
            m=F(round((lo+hi)/2*2**20),2**20)
            if s.ratio(m)>=1: lo=m
            else: hi=m
        return float((lo+hi)/2)
srt=lambda v: sorted(v,reverse=True)
def rnd(B): return srt(random.sample(range(B),N))
def near(B): v=[B*30]+random.sample(range(B),N-1); return srt(v if random.random()<.5 else [-a for a in v])
t0=time.time(); n=0; best=(-9,None); viol=0; mono=0; nm=0; cross=0
G=[F(-1,N-1)+F(k,24)*F(N,N-1) for k in range(24)]
while time.time()-t0<secs*.35:                             # single crossing + monotone e_1, e_2
    a,b=(rnd(300),rnd(300)) if random.random()<.6 else (near(20),near(20)); q=Pair(a,b); T=[t for t in G if t<q.tm]; r=[q.ratio(t) for t in T]; sgn=[x>=1 for x in r]; cross+= sgn!=sorted(sgn,reverse=True)
    for p in (1,2):
        e=[]
        for t in T:
            low=q.psi(1,t) if p==2 else F(pf,q.V*math.factorial(D))*sum(g*(a-t*q.R0)**D for a,g in q.A if a>t*q.R0); e.append(p*(1-t)*low/q.psi(p,t))
        mono+=any(e[i+1]<e[i]*(1-F(1,10**40)) for i in range(len(e)-1)); nm+=1
    n+=1; c=q.tc(); best=max(best,(c,(a,b)))
print(f'N={N}: {n} pairs; single-crossing failures {cross}; monotonicity failures of e_1,e_2: {mono} of {nm}; largest t_c so far {best[0]:.5f} at {best[1]}',flush=True)
k=0
while time.time()-t0<secs:
    x,y=(rnd(300),rnd(300)) if k else best[1]; c=Pair(x,y).tc(); st=100; k+=1; fail=0
    while fail<40 and time.time()-t0<secs:
        x2=srt([a+random.randint(-st,st) for a in x]); y2=srt([a+random.randint(-st,st) for a in y])
        if len(set(x2))<N or len(set(y2))<N: continue
        c2=Pair(x2,y2).tc()
        if c2>c: x,y,c,fail=x2,y2,c2,0
        else: fail+=1; st=max(2,int(st*.9))
    if c>best[0]: best=(c,(x,y))
c=best[0]; S=(1-c)*(N-1)/N; print(f'N={N}: {k} climbs, largest t_c {c:.5f} = {c*math.sqrt(N*N-1):.4f} standard deviations, at spectra {cen(best[1][0])} {cen(best[1][1])}; so sharp bound seen for eps <= {S:.4f}, K >= {S**-(N-1):.2f}')
