"""Scrambling reservoirs with a finite alphabet (paper: discussion after Proposition 12). Each reservoir has two
fixed, uniformly random Clifford unitaries on n = u+m qubits; every step reinitializes and measures the same m qubits,
and the inputs are uniformly random. Sign-free stabilizer simulation: the state after a step is Z_Q (+) S_u, with S_u
an isotropic subspace on the u memory qubits. For 24 reservoirs per size the script prints the fraction whose memory
became pure within 30*2^u steps, the median of the purification time tau (the number of steps until the memory is
pure; T* >= tau), and a fit of log2(median tau) against u."""
import random, statistics, math, time
random.seed(7)
def sp(a,b,n):
    m=(1<<n)-1; return ((((a>>n)&b&m))^((a&m)&(b>>n))).bit_count()&1
def make_tables(img,nbits):
    tabs=[]
    for k in range(0,nbits,8):
        t=[0]*256
        for b in range(1,256):
            low=b&-b; i=low.bit_length()-1
            t[b]=t[b^low]^(img[k+i] if k+i<nbits else 0)
        tabs.append(t)
    return tabs
def apply_t(tabs,g):
    r=0; k=0
    while g:
        r^=tabs[k][g&255]; g>>=8; k+=1
    return r
def global_images(n):
    seq=[random.randrange(1,1<<(2*n)) for _ in range(8*n)]; img=[]
    for i in range(2*n):
        g=1<<i
        for u in seq:
            if sp(g,u,n): g^=u
        img.append(g)
    return img
class Res:
    def __init__(self,n,imgs,Q):
        self.n=n; self.Q=Q; self.u=n-len(Q)
        self.zmask=sum(1<<q for q in Q); self.xmask=self.zmask<<n; self.clr=~self.zmask
        self.tabs=[make_tables(img,2*n) for img in imgs]
        self.ZQ=[[img[q] for q in Q] for img in imgs]
    def step(self,Su,a):
        gens=list(self.ZQ[a])   # the m reinitialized qubits, then the memory, after U_a
        tabs=self.tabs[a]; gens+=[apply_t(tabs,g) for g in Su]
        piv={}; K=[]; xmask=self.xmask
        for g in gens:
            while True:
                x=g&xmask
                if not x: K.append(g); break
                b=x&-x; p=piv.get(b)
                if p is None: piv[b]=g; break
                g^=p
        basis={}; clr=self.clr
        for g in K:
            g&=clr
            while g:
                h=g.bit_length(); p=basis.get(h)
                if p is None: basis[h]=g; break
                g^=p
        return list(basis.values())
    def forget_time(self,cap):
        Su=[]
        for t in range(1,cap+1):
            Su=self.step(Su,random.getrandbits(1))
            if len(Su)==self.u: return t,Su
        return None,Su
print("Scrambling reservoirs: purification time tau along random inputs vs memory qubits u  (24 reservoirs each, cap 30*2^u)")
print(f"{'u':>3} | "+" | ".join(f"{lab:>26}" for lab in ("1 measured (n=u+1)","u measured (n=2u)","2u measured (n=3u)")))
print(f"{'':>3} | "+" | ".join(f"{'purified':>9} {'med tau':>8} {'tau/2^u':>7}" for _ in range(3)))
t0=time.time(); fit=[]
for u in range(2,11):
    cells=[]
    for fam,m in (("1",1),("u",u),("2u",2*u)):
        n=u+m
        if n>24: cells.append(f"{'-':>9} {'-':>8} {'-':>7}"); continue
        ts=[]
        for _ in range(24):
            R=Res(n,[global_images(n) for _ in range(2)],list(range(m)))
            ts.append(R.forget_time(30*2**u)[0])
        done=[t for t in ts if t is not None]; med=statistics.median(done) if done else float('nan')
        cells.append(f"{len(done)/24:>9.2f} {med:>8.0f} {med/2**u:>7.2f}")
        if done: fit.append((u,math.log2(med)))
    print(f"{u:>3} | "+" | ".join(cells),flush=True)
mx=sum(a for a,_ in fit)/len(fit); my=sum(b for _,b in fit)/len(fit)
slope=sum((a-mx)*(b-my) for a,b in fit)/sum((a-mx)**2 for a,_ in fit)
print(f"least-squares slope of log2(median tau) against u: {slope:.2f}   (1.00 means tau ~ 2^u)   [{time.time()-t0:.0f}s]")

