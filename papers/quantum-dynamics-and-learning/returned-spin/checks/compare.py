# Largest memory noise per contact at which each test still certifies quantum memory, against contact strength.
#  half : returned > absorbed/2 with random background (all delays)      single: best one-delay partial-transpose test, background |0> or random
import sys,numpy as np,scipy.linalg as sl
from data import heis,I2,P
from echo import op
Z0=np.diag([1.,0.])
def sup(U,g,bg):                                                       # one step as a matrix on vec(memory), for port input M
    D=len(U)//2;m=int(np.log2(D));L=np.eye(D*D).reshape(D,D,D*D)
    for q in range(m):
        y=L.reshape(2**q,2,2**(m-q-1),2**q,2,2**(m-q-1),D*D);L=(1-g)*L+g*np.einsum('abcdk,xy->axbcydk',np.einsum('aibcidk->abcdk',y),I2).reshape(D,D,D*D)
    dep=L.reshape(D*D,D*D);V=U.reshape(2,D,2,D)
    inn=lambda M:dep@np.einsum('aixj,xy,akyl->ikjl',V,M,V.conj()).reshape(D*D,D*D);out=lambda M:np.einsum('aixj,xy,biyl->abjl',V,M,V.conj()).reshape(4,D*D);return inn,out,D
def half(U,g):
    inn,out,D=sup(U,g,I2);S=inn(I2);O=out(I2);w=np.eye(D).reshape(-1)/D;A=R=0
    for a in P:
        A+=1-np.trace((out(a/2)@w).reshape(2,2)@a).real
        x=inn(a/2)@w;x=np.linalg.solve(np.eye(D*D)-S+np.outer(w,np.eye(D).reshape(-1)),x);R+=np.trace((O@x).reshape(2,2)@a).real
    return R/A-.5
def single(U,g,bg,T=60):
    inn,out,D=sup(U,g,bg);S=inn(bg);O=out(bg);tr=np.eye(D).reshape(-1)
    w=np.linalg.lstsq(np.vstack([S-np.eye(D*D),tr]),np.r_[np.zeros(D*D),1.],rcond=None)[0]
    E=np.eye(2);x=np.array([inn(np.outer(E[i],E[j]))@w for i in(0,1) for j in(0,1)]).T;b=9
    for t in range(T):
        o=(O@x).T.reshape(2,2,2,2);C=o.transpose(0,2,1,3)/2;pt=C.transpose(2,1,0,3).reshape(4,4);b=min(b,np.linalg.eigvalsh((pt+pt.conj().T)/2)[0]);x=S@x
    return -b
def crit(f):
    lo,hi=1e-6,.9
    if f(lo)<=1e-12:return 0.
    for _ in range(26):
        c=np.sqrt(lo*hi);lo,hi=(c,hi) if f(c)>1e-12 else (lo,c)
    return lo
if __name__=='__main__':
    m=int(sys.argv[1])
    for t in map(float,sys.argv[2].split(',')):
        U=heis(m,t) if m<9 else None;a,b,c=crit(lambda g:half(U,g)),crit(lambda g:single(U,g,Z0)),crit(lambda g:single(U,g,I2))
        print(f'm={m} tau={t}: critical noise  half-law {a:.2e}   one-delay |0> {b:.2e}   one-delay random {c:.2e}   ratio {a/b if b else float("inf"):.1f}',flush=True)
