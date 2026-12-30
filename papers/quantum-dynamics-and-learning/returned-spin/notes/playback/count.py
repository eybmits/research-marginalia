# Count formula. Slow memory with g(s)=A s^-(1+theta): F_jk=A (j+k)^-(1+theta).
# Claim (infinite reservoir, all ages): N(S) -> ln^2(AS)/(2 pi^2 theta), i.e. lambda_N ~ exp(-pi sqrt(2 theta N)).
# Finite cutoff at age tau (elapsed time or size n^2/D): N=[L a - theta a^2/2]/pi^2, a=ln tau, for theta*a<L=ln(AS).
import numpy as np
from mpmath import mp
def spectrum(th,tmax,m=700):
    # log-spaced quadrature of the sum over ages: exact for j<=30, then blocks in ln j (kernel is smooth there)
    j=list(range(1,31));e=np.unique(np.round(np.geomspace(31,tmax+1,m)).astype(np.int64));c=(e[:-1]+e[1:]-1)/2;w=np.diff(e)
    j=np.array(j+list(c),float);w=np.array([1.]*30+list(w.astype(float)));return np.sort(np.linalg.eigvalsh(np.sqrt(w)[:,None]*(j[:,None]+j)**(-1-th)*np.sqrt(w)))[::-1]
def count(l,S):
    k=int((l*S>1).sum());return k+np.log(l[k-1]*S)/(np.log(l[k-1])-np.log(max(l[k],1e-300)))
if __name__=='__main__':
    for th in(.5,1/3,1.):
        l=spectrum(th,1e13);print(f'theta={th:.2f}: count at S=1e2,1e4,1e6,1e8,1e10:',' '.join('%.2f'%count(l,S) for S in(1e2,1e4,1e6,1e8,1e10)),'| ln^2 S/(2 pi^2 theta):',' '.join('%.2f'%(np.log(S)**2/(2*np.pi**2*th)) for S in(1e2,1e4,1e6,1e8,1e10)))
        x=np.array([1e4,1e6,1e8,1e10]);r=[count(l,S)**.5 for S in x];print('   slope of sqrt(count) per ln S: %.4f, predicted %.4f'%((r[-1]-r[-2])/np.log(100),1/np.pi/np.sqrt(2*th)))
    print('finite cutoff tau, theta=1/2, S=1e4 (count | formula):',' '.join('%.0e: %.2f|%.2f'%(t,count(spectrum(.5,t),1e4),((lambda L,a:(L*a-a*a/4)/np.pi**2)(np.log(1e4),np.log(t)))) for t in(60,1e3,1e4,1e6,1e8)))
