"""Monochrome plots. Run in the checks folder with the archived CSV files."""
import csv,math
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter,FixedLocator,NullLocator

plt.rcParams.update({'font.family':'serif','font.serif':['STIXGeneral','DejaVu Serif'],
 'axes.labelsize':10,'font.size':9,'mathtext.fontset':'stix','axes.spines.top':False,
 'axes.spines.right':False,'axes.linewidth':.65,'lines.linewidth':1.2,'lines.markersize':4.5,
 'xtick.direction':'out','ytick.direction':'out','xtick.major.size':3,'ytick.major.size':3,
 'pdf.fonttype':42,'legend.fontsize':8.6,'legend.frameon':False})
def read(name):return list(csv.DictReader(open(Path("results")/(name+'.csv'))))
def save(fig,path):
    path=Path(path);path.parent.mkdir(exist_ok=True,parents=True)
    fig.savefig(path,metadata={'Creator':'Matplotlib','CreationDate':None,'ModDate':None})
    plt.close(fig)
def ticks(a,x):a.set_xticks(x,[str(u) for u in x]);a.xaxis.set_minor_locator(NullLocator())
def heading(a,l,t):
    a.text(-.19,1.065,l,transform=a.transAxes,weight='bold',size=11)
    a.text(-.035,1.065,t,transform=a.transAxes,size=10)
def first(target):
    x=read('deployment_benchmark')
    y=read('paths')
    fig,ax=plt.subplots(1,2,figsize=(6.3,2.4))
    fig.subplots_adjust(left=.085,right=.983,top=.835,bottom=.205,wspace=.31)
    a=ax[0]
    heading(a,'a','Calibration on 12 qubits')
    xx=[4,16,64,256]
    a.set_xscale('log',base=2)
    for name,color,marker,label in [('tv_uniform','.45','s','Fair bits'),('tv_ising','black','^','Ising fit'),('tv_generator','black','o','Echo learner')]:
        h=np.array([[float(r[name]) for r in x if int(r['m'])==12 and float(r['offset'])==0 and int(r['echo_shots_or_zero_for_known_rate'])==u] for u in xx])
        a.errorbar(xx,h.mean(-1),yerr=h.std(axis=1,ddof=1),capsize=2,color=color,marker=marker,
            mfc='white' if name!='tv_generator' else color,label=label,lw=.95,elinewidth=.75)
    a.set_ylabel('Batch TV error');a.set_xlabel('Echo shots')
    a.set_ylim(0,.44);a.set_xlim(3,350);ticks(a,xx)
    a.set_yticks([0,.1,.2,.3,.4])
    a.text(5,.215,'Echo learner',fontsize=8.5)
    a.text(6,.289,'Ising fit',fontsize=8.5)
    a.annotate('',(10,.357),(10,.315),arrowprops=dict(arrowstyle='-',lw=.6))
    a.text(54,.417,'Fair bits',color='.35',fontsize=8.5,va='center')
    a=ax[1];heading(a,'b','Effect of faults during the gates')
    for fault,mrk,name in [('depolarizing','o','Depolarizing'),('X_lower','s','$X$ on one site'),('ZZ','^','$ZZ$')]:
        d=[r for r in y if r['order']=='round' and r['fault']==fault and int(r['m'])>=8]
        mm=np.array([int(r['m']) for r in d])
        val=np.array([float(r['rmse']) for r in d])
        a.loglog(mm,val,marker=mrk,mfc='black' if mrk=='o' else 'white',color='black',ms=4,lw=.85,label=name)
    a.set_ylabel('Relative RMS error')
    a.set_xlabel('Number of qubits');ticks(a,[8,32,128,512])
    a.set_yticks([.01,.03,.1,.3],['0.01','0.03','0.1','0.3'])
    a.set_ylim(.006,.85);a.yaxis.set_minor_locator(NullLocator())
    a.legend(loc='upper right',handletextpad=.45,borderaxespad=.05)
    save(fig,target)
def second(target):
    rows=read('iqp24')
    fig,ax=plt.subplots(1,2,figsize=(6.3,2.55))
    fig.subplots_adjust(left=.087,right=.983,top=.84,bottom=.205,wspace=.34)
    a=ax[0]
    heading(a,'a','Noiseless output against fair bits')
    mm=[8,12,16,20,24]
    mean_tv=[];mean_par=[]
    for m in mm:
        unique={r['program']:r for r in read('iqp'+str(m))}.values()
        mean_tv.append(np.mean([float(r['tv0']) for r in unique]))
        mean_par.append(np.mean([float(r['parity_max']) for r in unique]))
    a.axhline(1/math.e,ls=':',lw=.8,color='black')
    a.plot(mm,mean_tv,'o-',color='black',label='TV distance')
    a.plot(mm,mean_par,'s-',mfc='white',color='black',label='Largest parity bias')
    a.set(xlim=(7,25),ylim=(0,.43),xlabel='Number of qubits',ylabel='Mean over circuits')
    ticks(a,mm)
    a.text(8,.389,'TV distance',fontsize=8.7)
    a.text(22,.389,'$1/e$',fontsize=9)
    a.text(13,.13,'Largest parity bias',fontsize=8.7)
    a=ax[1];heading(a,'b','Noise with collision probability 1/24')
    x=np.arange(.01,8.5,.01)
    a.plot(x,[math.erf(math.sqrt(u/8)) for u in x],color='black',lw=1.,label='Limit')
    for noise,mrk,label in [('one_flip','o','One random flip'),('independent','s','Independent flips')]:
        ks=sorted({int(r['k']) for r in rows})
        v=np.array([[float(r['tv_batch']) for r in rows if r['noise']==noise and int(r['k'])==k] for k in ks])
        a.plot(np.array(ks)/24,v.mean(axis=1),marker=mrk,mfc='black' if mrk=='o' else 'white',color='black',ls='none',ms=4,label=label)
    a.set(xlim=(-.05,8.3),ylim=(0,1),xlabel='Shots / 24',ylabel='Batch TV distance')
    ticks(a,[0,1,2,4,6,8])
    a.legend(loc='lower right',handletextpad=.5)
    save(fig,target)
if __name__=="__main__":
    first('../figures/learning.pdf')
    second('build/collision.pdf')  # supporting data, not in the paper
