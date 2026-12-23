"""Theorem 4 (tail inequality) in exact arithmetic, no sampling. Usage: tail_exact.py N seconds seed
 Harish-Chandra-Itzykson-Zuber gives
E(T-t)_+^2 = 2 prod_{p<N} p! / (V(x)V(y)) * sum_sigma sgn(sigma) (sum x_i y_sigma(i) - t)_+^(D+2)/(D+2)!,  D=N(N-1)/2.
Integer spectra, exact fractions on the left, 60-digit decimals on the right. Also hill climbing towards a violation."""
import sys, random, itertools, math
from fractions import Fraction as F
from decimal import Decimal as Q, getcontext
getcontext().prec=60; N=int(sys.argv[1]); secs=float(sys.argv[2]); random.seed(int(sys.argv[3])); D=N*(N-1)//2
import time
def sg(p): return (-1)**sum(p[i]>p[j] for i in range(N) for j in range(i+1,N))
P=[(p,sg(p)) for p in itertools.permutations(range(N))]; pf=math.prod(math.factorial(p) for p in range(1,N)); CN=2*Q(N-1)**(N-1)/Q(N)**(N-1)/(N*(N+1))
def cen(v): S=sum(v); return [N*a-S for a in v]                                   # traceless integers
V=lambda v: math.prod(v[i]-v[j] for i in range(N) for j in range(i+1,N))
TS=[F(-1,N-1)]+[F(k,40) for k in range(-(40//(N-1)),39)]
def ratio(x,y,ts=TS):                                                               # max over t of LHS/RHS, x,y strictly decreasing integers
    x,y=cen(x),cen(y); R=(Q(sum(a*a for a in x))*Q(sum(a*a for a in y))).sqrt(); R0=F(R); c=F(2*pf,V(x)*V(y)*math.factorial(D+2)); A=[(sum(x[i]*y[p[i]] for i in range(N)),s) for p,s in P]; b=(Q(0),None)
    for t in ts:
        tt=t*R0; L=c*sum(s*(a-tt)**(D+2) for a,s in A if a>tt); r=Q(L.numerator)/Q(L.denominator)/(R*R*CN*(1-Q(t.numerator)/Q(t.denominator))**(N+1)); b=max(b,(r,t)); assert r<=1+Q(10)**-45,(x,y,t,r)
    return b
srt=lambda v: sorted(v,reverse=True)
def rnd(B): return srt(random.sample(range(B),N))
def near(B): v=[B*50]+random.sample(range(B),N-1); return srt(v if random.random()<.5 else [-a for a in v])
t0=time.time(); n1=n2=0; m1=m2=(Q(0),None)
while time.time()-t0<secs*.4: m1=max(m1,ratio(rnd(1000),rnd(1000))); n1+=1
while time.time()-t0<secs*.6: m2=max(m2,ratio(near(20),near(20))); n2+=1
hc=(Q(0),None); k=0
while time.time()-t0<secs:
    x,y=rnd(1000),rnd(1000); r=ratio(x,y); st=300; k+=1; fail=0
    while fail<60 and time.time()-t0<secs:
        x2=srt([a+random.randint(-st,st) for a in x]); y2=srt([a+random.randint(-st,st) for a in y]); 
        if len(set(x2))<N or len(set(y2))<N: continue
        r2=ratio(x2,y2)
        if r2[0]>r[0]: x,y,r,fail=x2,y2,r2,0
        else: fail+=1; st=max(3,int(st*.93))
    hc=max(hc,r)
print(f'N={N}: exact ratios, all t: {n1} random pairs max {float(m1[0]):.6f}; {n2} near-pure pairs max {float(m2[0]):.8f}; {k} climbs max {float(hc[0]):.8f}   (theorem: never above 1)')
