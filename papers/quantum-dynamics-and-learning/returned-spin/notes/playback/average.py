# Theorem 5: conserved charge + dephasing + time reversal, any real hopping. kappa=1-f^2, C=2+5/(2 kappa), v=sqrt(n-1), m-1=floor((n-1)/2C)>=1.
# (i) charge left inside c_s<=C at all ages; (ii) some age s>=m has |x_s|/|x_0| >= v(m-1)/(2s(s-1)); (iii) then the hidden fraction averaged
# over ages 1..s-1 is <= 2/(kappa(s-1)) ln[2s(s-1)/(v(m-1))].
import numpy as np,scipy.linalg as sl,sys
def go(n,f,kind,T,seed=0):
    r=np.random.default_rng(seed)
    if kind=='all2all':h=r.normal(size=(n,n));h=(h+h.T)/np.sqrt(2*n)
    else:h=np.diag(np.ones(n-1),1);h=h+h.T+(np.diag(r.uniform(-4,4,n)) if kind=='localised' else 0)
    u=sl.expm(-1j*h);m=np.full((n,n),f);np.fill_diagonal(m,1.);X=np.zeros((n,n),complex);X[0,0]=1;F=[];H=[];c=[]
    for _ in range(T):
        X=(u@(X*m)@u.conj().T)*m;X[0]=0;X[:,0]=0;F.append(np.linalg.norm(X)**2);H.append(np.linalg.norm(X.imag)**2/F[-1]);c.append(np.trace(X).real)
    F,H,c=map(np.array,(F,H,c));s=np.arange(1,T+1);v=np.sqrt(n-1);k=1-f*f;C=2+2.5/k;m1=int((n-1)/2/C)
    lb=np.log(F[0]/F[1:])/k/s[:-1];avg=np.cumsum(H)/s;t=f'{kind:9s} n={n:3d} f={f}: c<=C {bool(c.max()<=C)} (max {c.max():.2f}, C={C:.1f}); Theorem 4 log bound holds at all ages {bool((avg[:-1]<=lb+1e-12).all())}'
    if m1<1:print(t+' | Theorem 5 does not apply (n too small)');return
    q=[a for a in s if a>m1 and np.sqrt(F[a-1])>=v*m1/(2*a*(a-1))]
    if not q:print(t+f' | no qualifying age up to {T}');return
    b=lambda a:2/(k*(a-1))*np.log(2*a*(a-1)/(v*m1));bad=sum(avg[a-2]>b(a)+1e-12 for a in q)
    print(t+f' | qualifying ages {q[0]}..{q[-1]}, violations {bad}; at first: average hidden {avg[q[0]-2]:.4f} <= {b(q[0]):.3f}; at last: {avg[q[-1]-2]:.4f} <= {b(q[-1]):.3f}',flush=True)
for n,T in((20,600),(60,600),(200,600),(500,250)):
    for f in(.7,.95):go(n,f,sys.argv[1],T)
