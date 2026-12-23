"""Table S3: averages over the 8 circuits, from outputs/charge/."""
import glob, sys, numpy as np
from pathlib import Path
D=str(Path(__file__).parent/'outputs'/'charge')
names=['avg(8-15)','0x1','0xavg(4-7)','0xavg(8-15)','avg(2-3)x(4-7)','avg(4-7)x(8-15)','NARMA10']
R={}
for f in sorted(glob.glob(D+'/circuits_*.txt')):
    for l in open(f):
        a=l.split(); s,arm=int(a[0]),(float(a[1]),float(a[2])); key=a[3]+(' '+a[4] if a[3] in('cap','task','knock','Zonly','kernel') else ''); v=[float(x) for x in a[(5 if ' ' in key else 4):]]
        R.setdefault((arm,key),{})[s]=v
def m(arm,key): v=np.array(list(R[(arm,key)].values())); return v.mean(0),v.std(0,ddof=1)/len(v)**.5,len(v)
arms=sorted({k[0] for k in R if len(R[(k[0],'ranks')])==8}); lab={(1.,0.):'BOTH',(0.,0.):'coherence only',(1.,1.):'dephased'}
for arm in arms:
    print('==',arm,lab.get(arm,''),'n',m(arm,'ranks')[2]); print('  ranks lin/quad',m(arm,'ranks')[0],' lin mass by string length',' '.join('%.1e'%x for x in m(arm,'linmass')[0])); print('  quad mass by length',' '.join('%.1e'%x for x in m(arm,'quadmass')[0]))
    for S in ('10000','1000000'):
        c,e,_=m(arm,'cap '+S); print('  cap',S,'linear %.2f(%.2f)  linear from single Z %.2f  quadratic %.2f(%.2f)'%(c[0],e[0],c[1],c[2],e[2]))
        for k in ('task','knock','Zonly'): c,e,_=m(arm,k+' '+S); print('   %-6s'%k,S,' '.join('%.3f(%.3f)'%(x,y) for x,y in zip(c,e)))
if (1.,0.) in arms:
    print('paired, 1e6 shots:', names)
    g=lambda arm,k:np.array([R[(arm,k+' 1000000')][s] for s in range(1,9)])
    for t,d in (('both - dephased',g((1.,0.),'task')-g((1.,1.),'task')),('both - coherence only',g((1.,0.),'task')-g((0.,0.),'task')),('both - knocked out',g((1.,0.),'task')-g((1.,0.),'knock')),('knocked out - dephased',g((1.,0.),'knock')-g((1.,1.),'task'))):
        print('  %-24s'%t,' '.join('%+.3f(%.3f)[%d]'%(x,y,w) for x,y,w in zip(d.mean(0),d.std(0,ddof=1)/8**.5,(d>0).sum(0))))
print('best of the classical 6-bit machines, readout on all 63 patterns:', names)
K={}
for f in sorted(glob.glob(D+'/classical_*.txt')):
    for l in open(f):
        a=l.split()
        if a[4]=='all63': K.setdefault(a[3],{})[' '.join(a[:3])]=[float(x) for x in a[5:]]
for S,d in K.items(): V=np.array(list(d.values())); L=list(d); print('  shots',S,'machines',len(L),' '.join('%.3f (%s)'%(V[V[:,i].argmax(),i],L[V[:,i].argmax()]) for i in range(V.shape[1])))
