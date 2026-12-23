"""Theorem S2(b): the orbit of Z is mutually commuting (W isotropic, dim r).  Claim: |psi_x> takes at most 2^{2n+r(r+1)/2}
values up to phase at each time T.  Count distinct states directly.   usage: check_cheap_case.py n draws seed Tmax"""
import sys, numpy as np
Tmax=int(sys.argv[4]); sys.argv=sys.argv[:4]
import check_symmetries as oc
from f2 import *
n,d,S,rng=oc.n,oc.d,oc.S,oc.rng; z=1<<n; Td=np.where(oc.idx&1,np.exp(1j*np.pi/4),1); worst=0; cnt=0; tried=0
while cnt<oc.draws:
    M=S.random_matrix(); W=cyclic(S,M,z); B=W.vecs(); tried+=1
    if any(S.w(a,b) for a in B for b in B): continue
    cnt+=1; C=oc.unitary(M,[rng.choice((1,-1)) for _ in range(2*n)]); K=oc.pauli(rng.getrandbits(2*n) or 1); U=Td[:,None]*C
    cur=np.zeros((1,d),complex); cur[0,0]=1; mx=1
    for T in range(Tmax):
        w=cur@U.T; w=np.concatenate([w,w@K.T])
        i=np.argmax(np.abs(w)>1e-6,axis=1); ph=w[np.arange(len(w)),i]; w=w*(np.abs(ph)/ph)[:,None]
        key=np.round(np.concatenate([w.real,w.imag],1),5)+0.; _,ix=np.unique(key,axis=0,return_index=True); cur=w[ix]; mx=max(mx,len(cur))
    r=len(B); assert mx<=2**(2*n+r*(r+1)//2); worst=max(worst,np.log2(mx)/(2*n+r*(r+1)/2))
print(f"n={n}: {cnt} circuits with commuting orbit (from {tried} draws), T up to {Tmax}: bound never exceeded; largest log2(states)/bound = {worst:.2f}")
