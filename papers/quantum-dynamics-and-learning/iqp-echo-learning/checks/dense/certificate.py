"""Deterministic certificate for the 128-spin, 128-shot example.

No floating-point values enter an inequality. An interval is stored as two
signed integers, in units of 10^(-75). Products and reciprocals are rounded
outward, including in binary exponentiation. The powered expressions have
nonnegative bases in the proof. Only standard Python is needed.
"""
from math import comb, factorial, isqrt

P=10**75
class I:
    def __init__(self,l,h=None):
        self.l=l;self.h=l if h is None else h
        assert type(l) is int and type(self.h) is int and self.l<=self.h
    def __add__(self,x):
        x=v(x);return I(self.l+x.l,self.h+x.h)
    __radd__=__add__
    def __neg__(self):return I(-self.h,-self.l)
    def __sub__(self,x):return self+(-v(x))
    def __rsub__(self,x):return v(x)+(-self)
    def __mul__(self,x):
        x=v(x)
        s=[a*b for a in (self.l,self.h) for b in (x.l,x.h)]
        return I(min(s)//P,-((-max(s))//P))
    __rmul__=__mul__
    def inv(self):
        assert self.l>0
        return I(P*P//self.h,-((-P*P)//self.l))
    def __truediv__(self,x):return self*v(x).inv()
    def __rtruediv__(self,x):return v(x)*self.inv()
    def __pow__(self,x):
        assert type(x) is int
        if x<0:return self.inv()**(-x)
        y=v(1);b=self
        while x:
            if x&1:y=y*b
            x//=2
            if x:b=b*b
        return y
    def sqrt(self):
        assert self.l>=0
        return I(isqrt(P*self.l),isqrt(P*self.h)+1)
    def floor(self):
        assert self.h-self.l<P
        return self.l//P
    def __gt__(self,x):return self.l>v(x).h
    def __lt__(self,x):return self.h<v(x).l
    def out(self,n=10):
        def fmt(i):
            return ('-' if i<0 else '')+str(abs(i)//10**n)+'.'+str(abs(i)%10**n).zfill(n)
        return '['+fmt(self.l*10**n//P)+', '+fmt(-((-self.h*10**n)//P))+']'
def v(x):
    if isinstance(x,I):return x
    assert type(x) is int
    return I(x*P)
def f(x,y):
    return I(P*x//y,-((-P*x)//y))
def dec(x):
    integer,point,fract=x.partition('.')
    assert point
    return f(int(integer+fract),10**len(fract))

def bridge(n,r):
    N=n*(n-1)//2
    eta=1-16*r/15;d=eta**(-2)-1
    lower=v(0);upper=v(0)
    for w in range(1,n+1):
        l=n-w;L=l*(l-1)//2
        h=(l-1 if l%2==0 else l) if L else 1
        assert L%h==0 and h>=1
        b=f(2,w+1)
        c=f(2,2*w+1)+f(2,(2*w+1)*comb(2*w,w))
        mu=(1+2*b+c)/4
        var=(1+6*b+3*c+6*b*b)/16-mu**2
        assert var.l>=-1000
        # The line through two consecutive integer points of a convex
        # function lower bounds it at every integer, even outside the segment.
        q=(L*mu).floor()
        mean=(eta**(N-q))*(1+(L*mu-q)*(1/eta-1))
        pair=(1+d*mu)**h+comb(h,2)*d*d*(1+d)**(h-2)*var
        # comb(h,2) is the Taylor coefficient h(h-1)/2.
        second=eta**(2*N)*pair**(L//h)
        mass=f(comb(n,w),2**n)
        lower+=mass*mean
        upper+=mass*second
    return lower,upper

def echo_factor(n,eta,z):
    return sum(comb(n,w)*((1+z)/2)**(n-w)*((1-z)/2)**w*
               eta**(w*(2*n-w-1)//2) for w in range(n+1))

def lower_model_bound(n,k,a):
    # Additional check, not used in the paper: a bound for products of pairs. No Monte Carlo.
    D=2**n
    assert n==k==128
    assert dec('.087')<a<dec('.088')
    b=v(k).sqrt()*a
    assert dec('.98')<b<1
    for j in [2,4]:
        count=sum(comb(2*j,h)*2**(h*(2*j-h)) for h in range(j+1))
        assert count<=(2**8 if j==2 else 2**24)
    err=2**28*f(3,4)**n
    var=err+f(4,D)
    fourth=9+err+f(30,D)
    H=sum(comb(n,u) for u in range(1,19))
    bad=(var/dec('.01')**2+f((2**24+2**8)*H,D)/dec('.001')**2)
    assert bad<dec('.0006') and fourth<dec('9.001')
    # Large block chi-square sum B>=1.8.
    B=dec('1.8')
    e=dec('.0011')
    assert ((1+a*a*dec('.001')**2)**k-1).sqrt()<e
    assert 9*e<dec('.010')
    large=(1-e/B.sqrt())**2/(1+2*e/B.sqrt()+(dec('4.02')+2*(3*B).sqrt())/B)
    assert large>dec('.17')
    # Smaller B. The exponential bound on the full product L2 norm squared
    # follows by truncating the Taylor series at 19 with a geometric tail.
    ex=sum(B**i/factorial(i) for i in range(20))+B**20/factorial(20)/(1-B/21)
    assert ex.sqrt()<dec('2.46')
    tail=(B**10/factorial(10)/(1-B/11)).sqrt()
    assert tail<dec('.011')
    vmax=dec('1.01'); hsmall=dec('.001')
    mean_q=ex.sqrt()*hsmall+tail*vmax.sqrt()
    assert mean_q<dec('.014')
    assert b*dec('.99')>dec('.97')
    assert b*dec('.99')-mean_q>dec('.955')
    q2=vmax+ex.sqrt()*(3*hsmall/v(k).sqrt()+v(2).sqrt()*hsmall**2)+tail*v(3).sqrt()*vmax
    assert q2<dec('1.031') and tail/v(k).sqrt()<dec('.001')
    assert vmax+vmax**2<dec('2.031') and a*vmax.sqrt()<dec('.089')
    assert q2+dec('2.031')-dec('.97')+mean_q+dec('.50')<dec('2.64')
    z=dec('.32')
    assert z*dec('.955')-z*z*dec('2.64')/2>dec('.17')
    assert z*z*dec('.09')/2<dec('.0047')
    lower=dec('.17')*(1-bad)-dec('.0047')*fourth.sqrt()
    print('Probability of excluded programs, upper',bad.out())
    print('Mixture vs any product of pairs, lower',lower.out())
    return lower

def log_score_bound(n,k,a,mu,m2):
    # Degree 14 visible log probabilities on the full array. E_U |f|^3 is
    # at most 2^(3d/2) for ||f||_2=1 by hypercontractivity.
    d=14
    r0=f(1,2**21)
    D=2**n
    eps=f(1,32*k*2**42)
    assert (1+eps)**k-1<r0**2/16
    bad=f(sum(comb(n,j) for j in range(1,d+1)),D)/eps
    assert bad<dec('.00011')
    v2=1+2**28*f(3,4)**n+f(2,D)
    var=(m2-2*a*mu+a*a*(1-f(1,D)))
    base=a*a/2*(1-f(1,D)-(bad*v2).sqrt())-a**3/6*(2+bad)
    lower=k*(base-var.sqrt()*a/(1-a))-r0**2/16
    print('Degree-14 log model exclusion probability, upper',bad.out())
    print('Degree-14 expected forward KL lower bound (nats)',lower.out())
    assert lower>dec('.412')
    return lower

def run():
    n=k=128
    N=comb(n,2);r=f(3,10000)
    eta=1-r*16/15;a=(1-r)**N
    p=(1-eta.sqrt())*15/16
    mu,m2=bridge(n,r)
    mass=1-f(1,2**n)
    print('No-fault probability a',a.out())
    print('Nonidentity probability per physical pair pulse',p.out())
    print('Bridge first moment, lower',mu.out())
    print('Bridge second moment, upper',m2.out())
    cap=dec('.25')
    assert (m2/mass).sqrt()<2/v(k).sqrt()<cap
    exact_upper=(k*(m2-2*a*mu+a*a*mass)/(2*(1-a))).sqrt()
    print('Known-rate batch TV, upper',exact_upper.out())
    assert exact_upper<dec('.029')
    model=lower_model_bound(n,k,a)
    print('Noisy target vs products of arbitrary pairs, lower',(model-exact_upper).out())
    assert model-exact_upper>dec('.127')
    kl_lower=log_score_bound(n,k,a,mu,m2)
    for t in (64,128,256,512,1024,2048,4096):
        z=1-f(15,16*t)
        b1=echo_factor(n,eta,z)**t
        b2=echo_factor(n,eta,z**2)**t
        upper=(k*(m2-2*b1*mu+b2*mass)/(2*(1-cap))).sqrt()
        print(f'{t:4d} echoes, batch TV upper {upper.out()}, expected clean calls upper {(k*b1).out(6)}')
        if t==1024:
            assert upper<dec('.064') and k*b1<12
            kl_upper=2*upper**2
            assert kl_upper<dec('.0081') and kl_lower>51*kl_upper
            print('     Generator expected forward KL upper (nats)',kl_upper.out())
            print('     KL improvement factor lower bound',(kl_lower/kl_upper).out(6))
        if t==2048:
            assert upper<dec('.054')
    print('All interval inequalities verified.')
if __name__=='__main__':run()
