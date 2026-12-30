# Improved count: phase-space (Weyl) count with the full symbol of F_jk=A(j+k)^-p, p=1+theta, ages start at 1/2 (midpoint rule):
# N(S,tau) = 1/(2 pi) int dw min( ln(2 tau), [ln(S A 2^theta Phi(w))]_+/theta ), Phi=|Gamma(p/2+iw)|^2/Gamma(p). No free parameter.
import numpy as np
from scipy.special import loggamma
from count import spectrum,count
def N(S,th,tau=np.inf,A=1.):
    w=np.linspace(-60,60,240001);p=1+th;l=np.log(S*A)+th*np.log(2)+2*loggamma(p/2+1j*w).real-loggamma(p).real
    return np.minimum(np.log(2*tau),np.maximum(l,0)/th).sum()*(w[1]-w[0])/2/np.pi
if __name__=='__main__':
    for th,mx in((.5,1e17),(1.,1e13)):
        l=spectrum(th,mx,1100)
        print(f'theta={th}, all ages: S (exact|improved|leading):',' '.join('%.0e: %.2f|%.2f|%.2f'%(S,count(l,S),N(S,th),np.log(S)**2/(2*np.pi**2*th)) for S in(1e2,1e3,1e4,1e6,1e8)))
    print('theta=.5, S=1e4, ages up to tau (exact|improved):',' '.join('%.0e: %.2f|%.2f'%(t,count(spectrum(.5,t),1e4),N(1e4,.5,t)) for t in(60,1e3,1e4,1e6,1e8)))
