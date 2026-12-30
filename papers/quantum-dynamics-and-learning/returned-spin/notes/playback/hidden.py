# When does the hidden (time-reversal-odd) part x^- of an old memory vanish?  h_j=|x_j^-|^2/|x_j|^2, F_jk=<x_j,x_k>, E=averaged step.
# Theorem 4 (dephasing): step M=N^(1/2) Ad_U N^(1/2), U=U^T, N^(1/2) multiplies every Z-basis off-diagonal element by <=f.
#     Then h_j <= (1-F_{j+1,j+1}/F_jj)/(1-f^2).  Any size, any U.
# Theorem 6 (no noise; t=1 is always optimal): with D_j=1-F_{j,j+1}/F_jj and c_j(t)=<x_j^-,E^t x_j^->/|x_j^-|^2:  h_j <= D_j t^2/(1-c_j(t)) for every t (sharper than a first version with 2 D t^2/(1-c)^2).
import numpy as np,scipy.linalg as sl
def report(name,x,step,kappa,ages):
    n2=lambda a:np.vdot(a,a).real;out=[];ok4=ok5=True
    F=[n2(a) for a in x];
    for j in range(len(x)-1):
        h=n2(x[j].imag)/F[j]
        if F[j]<1e-20*F[0]:break
        b4=(1-F[j+1]/F[j])/kappa if kappa else np.nan
        D=1-np.vdot(x[j],x[j+1]).real/F[j];o=1j*x[j].imag;w=o;b5=np.inf;tb=0
        if n2(o)>1e-24*F[0]:
            for t in range(1,41):
                w=step(w);c=np.vdot(o,w).real/n2(o);b=max(D,0)*t*t/(1-c)
                if b<b5:b5,tb=b,t
        ok4&=not(kappa and h>b4+1e-9);ok5&=h<=b5+1e-9
        if j+1 in ages:out.append(f'{j+1}: {h:.3f}|{b4:.2f}|{b5:.2f}(t={tb})')
    print(f'{name:36s} bounds hold: {ok4 if kappa else "-"}, {ok5} | age: hidden|Thm4|Thm6  '+'  '.join(out),flush=True)
if __name__=='__main__':
    from check import op,u1,ising,X,Y,Z,trA
    import sys;pick=sys.argv[1:];n=6;D=2**(n-1);q=np.arange(2**n);ham=np.array([[bin(a^b).count('1') for b in q] for a in q]);r=np.random.default_rng(2)
    xx=sum(op(n,{i:X,i+1:X})+op(n,{i:Y,i+1:Y}) for i in range(n-1))/2;R=r.normal(size=(2**n,)*2);R=(R+R.T)/2**(n/2)
    for nm,H,t in(('U(1) chain',u1(n),2.),('U(1) chain + fields',u1(n,1.),2.),('Ising chain',ising(n),1.5),('free XX',xx,1.),('random real H',R,1.)):
        if pick and nm.split()[0] not in pick:continue
        U=sl.expm(-1j*H*t)
        for e in(1.,.9,.6):                                 # single-qubit off-diagonal factor per half layer
            N=e**ham
            def step(x):
                m=np.kron(np.eye(2)/2,x)*N;return trA((U@m@U.conj().T)*N)
            x=[trA((U@(np.kron(Z,np.eye(D)/D/2)*N)@U.conj().T)*N)]
            for _ in range(41):x.append(step(x[-1]))
            report(f'{nm}, f={e}',x,step,1-e*e if e<1 else 0,(2,5,10,20,40))
