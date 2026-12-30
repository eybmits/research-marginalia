import json,numpy as np,matplotlib as mpl;mpl.use('pdf');import matplotlib.pyplot as plt,matplotlib.ticker
from matplotlib.patches import FancyBboxPatch,Circle
mpl.rcParams.update({'font.family':'STIXGeneral','mathtext.fontset':'stix','font.size':8.5,'axes.linewidth':.6,'xtick.major.width':.6,'ytick.major.width':.6,'axes.spines.top':False,'axes.spines.right':False,'xtick.labelsize':8,'ytick.labelsize':8,'pdf.fonttype':42})
B,O,A,K,G='#257de0','#f47230','#00b894','#191919','#666666';d=json.load(open('records/data.json'))
def tag(a,s,x=-.17,y=1.03):a.text(x,y,s,transform=a.transAxes,fontsize=9.5,color=K,va='bottom')
f,(s,a)=plt.subplots(2,1,figsize=(3.4,3.75),gridspec_kw=dict(height_ratios=[1,2.05],hspace=.32))
s.set_xlim(0,10);s.set_ylim(0,3.1);s.axis('off');s.add_patch(FancyBboxPatch((3.3,1.75),3.4,1.05,boxstyle='round,pad=0,rounding_size=.18',fc='#eeeeee',ec=G,lw=.7));s.text(5,2.27,'hidden memory',ha='center',va='center')
for x in(.7,1.7,2.7):s.add_patch(Circle((x,.75),.24,fc='#cce3fd',ec=B,lw=.8));s.annotate('',(x+.21,1.0),(x-.02,.5),arrowprops=dict(arrowstyle='-|>',lw=.8,color=K,mutation_scale=6))
s.add_patch(Circle((5,.75),.24,fc='#cce3fd',ec=B,lw=.8))
for x in(7.3,8.3,9.3):s.add_patch(Circle((x,.75),.24,fc='white',ec=B,lw=.8))
s.annotate('',(5,1.72),(5,1.02),arrowprops=dict(arrowstyle='<->',lw=.9,color=K,mutation_scale=7))
for x in(3.3,5.7):s.annotate('',(x+1.0,.75),(x,.75),arrowprops=dict(arrowstyle='-|>',lw=.8,color=G,mutation_scale=7))
s.text(1.7,.08,'fresh random spins',ha='center',va='center',color=K);s.text(8.3,.08,'measured outputs',ha='center',va='center',color=K);tag(s,'(a)',-.0,.86)
x=np.array(d['theta'])/np.pi;a.axhspan(.5,1.0,color='#f3f3f3',lw=0);a.axhline(.5,color=K,lw=.8,ls=(0,(4,2)))
a.plot(x,d['q'],color=B,lw=1.7);a.plot(x,d['c_xy'],color=O,lw=1.7);a.plot(x,d['c_ex'],color=A,lw=1.7)
a.text(.26,.945,'coherent memory',color=K,ha='center',va='top');a.text(.26,.72,'impossible for a classical memory',color=G,ha='center',va='center',style='italic')
a.text(.49,.515,'classical limit 1/2',ha='right',va='bottom',color=K);a.text(.03,.41,'measured, XY contact',ha='left',va='center',color=K);a.text(.03,.29,'measured, exchange contact',ha='left',va='top',color=K)
a.set_xlim(0,.5);a.set_ylim(0,1.05);a.set_xlabel(r'contact strength $\theta/\pi$');a.set_ylabel('returned / absorbed spin');tag(a,'(b)',-.17,.98)
f.savefig('../figures/fig1.pdf',bbox_inches='tight',pad_inches=.02)
c=d['chain'];f,(p,q,r)=plt.subplots(1,3,figsize=(7.05,2.05),gridspec_kw=dict(wspace=.42));t=np.arange(1,31);n=np.array(c['nn'])[:30]
p.axhspan(1,1.3,color='#f3f3f3',lw=0);p.axhline(1,color=K,lw=.8,ls=(0,(4,2)));p.vlines(t,0,n,color=B,lw=1.1);p.plot(t,n,'o',color=B,ms=3.2);p.set_ylim(0,1.3);p.set_xlim(0,31);p.set_xlabel(r'delay $t$ (contacts)');p.set_ylabel(r'$\Vert G(t)\Vert_1$');p.text(30.5,.965,'every single echo is classical',ha='right',va='top',color=K);p.text(30.5,1.15,'quantum',ha='right',va='center',color=G,style='italic');tag(p,'(a)',-.24)
T=60;q.axhspan(.5,1,color='#f3f3f3',lw=0);q.axhline(.5,color=K,lw=.8,ls=(0,(4,2)));tt=np.arange(1,T+1)
st=lambda g,g0:[sum((L-u)*g[u-1] for u in range(1,L))/(L*(3-g0)) for L in tt]
q.plot(tt,st(c['g'],c['g0']),color=B,lw=1.7);q.plot(tt,st(c['g_c'],c['g0_c']),color=O,lw=1.7);q.set_xlim(0,T);q.set_ylim(0,1.05);q.set_xlabel(r'stream length $L$');q.set_ylabel('returned / absorbed');q.text(T-1,.80,'coherent',ha='right',va='top',color=K);q.text(T-1,.21,'measured each time',ha='right',va='top',color=K);q.text(T-1,.515,'classical limit',ha='right',va='bottom',color=K);tag(q,'(b)',-.24)
import re
CO=np.array([[float(a),max(float(b),float(e))] for a,b,e in re.findall(r'm=(\d+):.*10 later (\S+) \| all others (\S+) ',open('outputs/conditioned.txt').read())])
from mixed import hidden
M=np.arange(3,101);h=np.array([hidden(int(q)) for q in M]);u=1/(M+1);r.fill_between(M,h,u,color='#cce3fd',lw=0);r.loglog(M,u,color=B,lw=1.7);r.loglog(M,h,color=O,lw=1.7)
r.text(98,.055,'returned spin',color=K,ha='right',va='bottom');r.text(3.6,4e-6,'one delay alone',color=K,ha='left',va='bottom');r.plot(CO[:,0],CO[:,1],'o',color=K,ms=3.4,mfc='white',mew=.8);r.text(98,2.2e-4,'one delay +\nall outputs',color=K,ha='right',va='center',linespacing=1.0)
r.set_xlabel(r'hidden spins $m$');r.set_ylabel(r'tolerated noise $\gamma$');r.set_xlim(3,100);r.set_ylim(1e-6,1);r.set_xticks([3,10,30,100],['3','10','30','100']);r.xaxis.set_minor_formatter(mpl.ticker.NullFormatter());tag(r,'(c)',-.24)
f.savefig('../figures/fig2.pdf',bbox_inches='tight',pad_inches=.02)
g=np.array(d['gamma']);k=np.array(d['cert'],float);m=k>0;f,r=plt.subplots(figsize=(3.4,2.3));z=np.geomspace(1e-5,.05,50);r.loglog(z,z**-.5,color=G,lw=.8);r.loglog(g[m],k[m],'o',color=B,ms=4);r.text(3.2e-4,85,r'$\gamma^{-1/2}$',color=G,ha='left');r.set_xlabel(r'memory noise per contact $\gamma$');r.set_ylabel(r'excluded run length $k$');r.set_xlim(6e-6,.4);r.set_ylim(.8,500)
f.savefig('../figures/figS1.pdf',bbox_inches='tight',pad_inches=.02)
