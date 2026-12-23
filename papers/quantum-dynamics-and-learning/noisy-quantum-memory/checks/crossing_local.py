"""Proposition S5 close to the pure pair: 1-t=v small, angles^2 ~ v. Exact fractions, ratio F/pure must stay below 1. Usage: crossing_local.py N seconds seed"""
import sys,random,time,math
sys.argv=[sys.argv[0],sys.argv[1],'0',sys.argv[3],sys.argv[2]]
from pathlib import Path
src=(Path(__file__).parent/'crossing_exact.py').read_text().split("t0=time.time(); n=0;")[0]; exec(src)
secs=float(sys.argv[4]); t0=time.time(); worst={}; n=0
def tilt(th):                                                # integer spectrum close to P + th*h
    h=[random.gauss(0,1) for _ in range(N-1)]; m=sum(h)/(N-1); h=[a-m for a in h]; r=math.sqrt(sum(a*a for a in h)); k=math.sqrt(N/(N-1)); B=10**9
    return srt([round(B*k*(1-1/N)*math.cos(th))]+[round(B*(-k/N*math.cos(th)+math.sin(th)*a/r)) for a in h])
while time.time()-t0<secs:
    v=10**random.uniform(-4,-.3); a,b=[math.sqrt(v)*10**random.uniform(-1.5,.5) for _ in range(2)]
    if random.random()<.3: b=a
    x,y=tilt(min(a,1.2)),tilt(min(b,1.2))
    if len(set(x))<N or len(set(y))<N: continue
    q=Pair(x,y); t=1-F(v); r=float(q.ratio(t)) if t<q.tm else 0.; key=int(math.floor(math.log10(v))); worst[key]=max(worst.get(key,(0,)),(r,round((a*a+b*b)/v,4))); n+=1
print(f'N={N}: {n} near-pure pairs; largest F/pure by decade of 1-t (with angle^2/(1-t)):',dict(sorted(worst.items())))
