"""Second, separate checks of numbers in the paper: Theorem 7 (integral done analytically), Theorem S11, Theorem S12, Table 1 and Theorem 12."""
from fractions import Fraction as F
from math import comb, log, sqrt, log2, exp, lgamma
import numpy as np
from numpy.polynomial import Polynomial as P

# 1. Certificate of the two-fixed-gates theorem, integral done analytically piece by piece.
s,m,b=5,11,4.5; theta,mu,nu=0.2527,4.532,0.482
rho=2.0**-m*((m+sqrt(m*m+8))/sqrt(8))**2
x=P([0,1])
def Rpoly(sign):            # sign=+1 for x>=1, -1 for x<=1
    r=comb(s,2)*rho*(x**2-1)
    for j in range(3,s+1): r=r+comb(s,j)*2**(j-2)*rho*(sign*(x-1))**j
    return r
R0=Rpoly(-1)(0.0)
def piece(sign,lo,hi):
    f=Rpoly(sign)-R0-theta*x**s+mu*x-nu
    rts=sorted(r.real for r in f.roots() if abs(r.imag)<1e-12 and lo<r.real<hi)
    pts=[lo]+rts+[hi]; tot=0
    c=f.coef
    def prim(t): return (c[0]*log(t) if t>0 else 0)+sum(c[k]*t**k/k for k in range(1,len(c)))
    for a,d in zip(pts[:-1],pts[1:]):
        mid=(a+d)/2
        if f(mid)>0: tot+=prim(d)-prim(a)
    return tot,rts
i1,r1=piece(-1,0.0,1.0); i2,r2=piece(+1,1.0,1e6)
lead=2**(s-2)*rho-theta
cert=1-mu+nu+R0+s/(2*b)*(i1+i2)
print('two gates: rho_11=%.5f leading coefficient %.4f (<0 needed) roots %s %s Cert=%.6f loss*K=%.5f'%(rho,lead,np.round(r1,4),np.round(r2,4),cert,log(1/theta)/(b*m)))

# 2. Catalan law: exact averaged walk against Cat(2j-1)/(2*4^(2j-1))
def cat(n): return comb(2*n,n)//(n+1)
ok=True
for j in range(1,13):
    L=2*j+4; z=[F(0)]*(L+2); z[1]=F(1)
    for step in range(j):
        for start in (1,2):
            n=z[:]
            for a in range(start,L,2):
                av=(z[a]+z[a+1])/2; n[a]=n[a+1]=av
            z=n
        z[1]=F(0)
    ok&=(sum(v*v for v in z)==F(cat(2*j-1),2*4**(2*j-1)))
print('Catalan law exact for j=1..12:',ok, ' constant j^1.5*M at j=2000: %.4f'%(exp(lgamma(2*3999+1)-2*lgamma(4000)-log(4000)-log(2)-3999*log(4))*2000**1.5))

# 3. The two quadratic-form conditions of the size ceiling, exact, for Y=3..3000
a1=a2=True
for Y in range(3,3001):
    Yf=F(Y); base=Yf*(Yf**2-1)*(Yf-2)
    A=6*(2*Yf-1)/base; C=6*Yf-1-12*(Yf-1)/(Yf+1); a1&=(F(288)/(Yf+1)**2<=4*A*C)
    A=(3*Yf**2+6*Yf-6)/base; C=3*Yf-F(5,2)-3*(Yf-1)/(Yf+1); a2&=(F(36)/(Yf+1)**2<=4*A*C)
print('size ceiling, 2x2 conditions Y=3..3000:',a1,a2)

# 4. Table entries for the law and recall numbers
for n in (1,2,3,5,10,20): print(n,[round((2**n-1)*log2(1/e),1) for e in (1e-2,1e-3,1e-4)])
print('recall: 10 qubits x 1000 shots -> %.0f bits = %.0f bytes; window for 1%%: l=%d'%(2*log(2)*1e4,2*log(2)*1e4/8,next(l for l in range(1,40) if 2**(1-l)/0.383<=0.01)))
