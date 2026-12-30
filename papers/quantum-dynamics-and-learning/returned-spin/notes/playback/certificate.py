# Certificate: reversible dynamics with dephasing (kappa=1-f^2). F_J <= (1/J)[sum_{j<=J} g(2j) + 2(F_1-F_{J+1})/kappa]; only g and F_1<=1 needed.


import numpy as np,scipy.linalg as sl
from check import u1,ising,Z,I2,trA
n=6;D=2**(n-1);w=np.array([bin(i).count('1') for i in range(2*D)]);ham=np.array([[bin(a^b).count('1') for b in range(2*D)] for a in range(2*D)])
for name,H,t in(('U(1) chain + fields',u1(n,1.5),1.),('Ising chain',ising(n),.8)):
  U=sl.expm(-1j*t*H)
  for f in(.95,.7):
    N=f**ham;k=1-f*f;zz=np.kron(Z,np.eye(D))
    step=lambda M:N*(U@(N*M)@U.conj().T)
    x=trA(step(np.kron(Z/2,np.eye(D))));xs=[x];gs=[np.trace(zz@step(np.kron(Z/2,np.eye(D)))).real/D]
    for _ in range(161):
        R=step(np.kron(I2/2,x));gs.append(np.trace(zz@R).real/D);x=trA(R);xs.append(x)
    F=np.array([np.linalg.norm(a)**2/D for a in xs]);hid=np.array([np.linalg.norm(a.imag)**2/D for a in xs]);g2=np.array([gs[2*j-1] for j in range(1,81)])
    print(name,'f',f,'identity err %.0e'%abs(g2-F[:80]+2*hid[:80]).max(),'F nonincreasing',bool((np.diff(F)<1e-15).all()),'|',' '.join(f'J={J}: F={F[J-1]:.4f} <= {(g2[:J].sum()+2*(F[0]-F[J])/k)/J:.3f} (probe only: {(g2[:J].sum()+2/k)/J:.3f})' for J in(5,20,80)))
