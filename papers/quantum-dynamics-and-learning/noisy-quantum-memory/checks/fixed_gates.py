"""Theorem 7 and Proposition S10: norms of M^11 from spin matrices and the certificate integral by quadrature. Needs SciPy."""
import numpy as np; from math import comb,log; from scipy.linalg import expm; from scipy.integrate import quad; from scipy.spatial.transform import Rotation as R
ax=np.array([1,1,1])/3**.5; t=np.array([np.cos(np.pi/8),np.sin(np.pi/8),0]); w=[0,0,0]
def spin(l):
    m=np.arange(l,-l-1,-1.); J=np.diag(np.sqrt(l*(l+1)-m[1:]*(m[1:]+1)),1); return (J+J.T)/2,(J-J.T)/2j,np.diag(m)
for l in range(1,61):
    J=spin(l); c=expm(-2j*np.pi/3*sum(a*b for a,b in zip(ax,J))); T=expm(-1j*np.pi*sum(a*b for a,b in zip(t,J))); M=(c+c.conj().T)@T/2
    ev=np.abs(np.linalg.eigvals(M)); w[0]=max(w[0],ev.max()); w[1]=max(w[1],np.linalg.norm(np.linalg.matrix_power(M,11),2)**2); w[2]=max(w[2],min(np.abs(ev[:,None]-np.array([2**-.5,.5])).min(1).max(),1))
m=11; rho=2.**-m*((m+(m*m+8)**.5)/8**.5)**2
print(f'degrees 1..60: largest |eigenvalue| of M {w[0]:.6f} (theorem 0.707107), largest distance of any |eigenvalue| from 0.7071 or 0.5: {w[2]:.1e}; |M^11|^2 {w[1]:.4f} against rho {rho:.4f}')
s,b,th,mu,nu=5,4.5,.2527,4.532,.482; Rf=lambda x:comb(s,2)*rho*(x*x-1)+sum(comb(s,j)*2**(j-2)*rho*abs(x-1)**j for j in range(3,s+1)); f=lambda x:max(0,Rf(x)-Rf(0)-th*x**s+mu*x-nu)
x=np.linspace(1e-6,8,2000001); v=np.maximum(0,comb(s,2)*rho*x*x+sum(comb(s,j)*2**(j-2)*rho*(np.abs(x-1)**j-1) for j in range(3,s+1))-th*x**s+mu*x-nu)
I=((v[1:]/x[1:]+v[:-1]/x[:-1])/2*np.diff(x)).sum(); print('support of the integrand',x[v>0].min().round(4),x[v>0].max().round(4),'| certificate',round(1-mu+nu+Rf(0)+s/2/b*I,6),'(must be <= 0) | constant',round(log(1/th)/b/m,5))
G=[R.from_rotvec(sg*2*np.pi/3*ax).as_matrix()@R.from_rotvec(np.pi*t).as_matrix() for sg in (1,-1)]
r=np.zeros((3,3)); r[2,2]=1
for _ in range(200): r=sum(g@r@g.T for g in G)/2
print('second moments minus 1/3 after 200 steps',abs(r-np.eye(3)/3).max())
