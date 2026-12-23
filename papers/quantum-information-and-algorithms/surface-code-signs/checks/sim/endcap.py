"""Independent finish for d=4k+1 with two fired checks at the right boundary.
Guards surround only the first k-1 centers. Every exterior sign is averaged.
"""
from transfer import configs,strip,sectors
import numpy as np

def cap(t,ratio):
    # A at (4k-4,4), B at (4k-2,6). Incoming midpoint x=4k-6 has sign r.
    # Shared random neighbors of A and B have slopes (2,2,a).
    # All other neighbors, except the endpoints and incoming left guards p,
    # are independent. Unmeasured to unmeasured gates cancel.
    s=configs(2)
    a=configs(3)[:,0]
    # signs of shared 3, unique A two, unique B four, incoming p two
    v=configs(11)
    chi=v[:,:3]@np.array([2,2,ratio])
    A=chi+v[:,3:5]@np.array([2,ratio])+ratio*v[:,9:11].sum(axis=1)
    B=chi+v[:,5:9]@np.array([2,ratio,ratio,ratio])
    phase=np.exp(2j*t*v[:,9:11]@s.T)
    vals=np.stack([((np.sin(t*(A+2*i))/t)**2) for i in [1,-1]])
    br=np.stack([((np.sin(t*(B+2*i))/t)**2) for i in [1,-1]])
    ans=[]
    for b in [0,1]:
        kernel=vals*((br[0]+(-1)**b*br[1])/2)
        out=np.einsum("ru,ui,uj->rij",kernel,phase,phase.conj())/len(v)
        ans.append(out[(1-a)//2].reshape(-1))
    # Closed form of odd cap vector up to a scalar.
    u=s
    h=np.sin(4*t*a[:,None]+2*t*ratio*u.sum(axis=1))
    p=np.exp(2j*t*u@s.T)
    g=np.einsum("ru,ui,uj->rij",h,p,p.conj()).reshape(-1)/4
    C=np.cos(4*t)**2*np.cos(2*t*ratio)**4
    K=C*np.sin(4*t)*np.mean(np.sin(2*t*chi)**2)/(4*t**4)
    assert np.max(abs(ans[1]-g*K))<1e-8
    return np.stack(ans)

def moment_cap(k,t,ratio=.7):
    L,T,r=strip(t,ratio)
    R=cap(t,ratio)
    v=(L@np.linalg.matrix_power(T,k-2)*R).sum(axis=1)
    assert max(abs(v.imag))<1e-10*abs(v[0])
    return v.real*t**(2*k+2)

if __name__=="__main__":
    L,T,r=list(sectors(.04))[1]
    v=r/np.linalg.norm(r)
    u=cap(.04,.7)[1,:64]
    print("relative orthogonal component at terminal",np.linalg.norm(u-v*(v.conj()@u))/abs(v.conj()@u))
    print("after one step",np.linalg.norm(T@u-v*(v.conj()@T@u))/abs(v.conj()@T@u))
