"""Black-and-white plots. Uses the supplied, reproducible CSV tables."""
from pathlib import Path
import numpy as np
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'serif','font.serif':['STIXGeneral','DejaVu Serif'],'font.size':10,
                     'mathtext.fontset':'stix','axes.spines.right':False,'axes.spines.top':False,
                     'pdf.fonttype':42,'axes.linewidth':.7,'lines.linewidth':1.2,'lines.markersize':4.4})
dest=Path('../figures');dest.mkdir(parents=True,exist_ok=True)
def data(name):
    with open('results/'+name+'.csv') as f:
        return list(csv.DictReader(f))

def chart():
    z=data('qoptimal')
    fig,(left,right)=plt.subplots(1,2,figsize=(6.3,2.50))
    fig.subplots_adjust(left=.104,right=.986,bottom=.21,top=.88,wspace=.37)
    for pat,col,sym,style,name in [('0','unrestricted','o','-','Ordinary, any recovery'),
                                  ('1','opt','s','--','Signed, Pauli recovery')]:
        both=sorted([(float(t['theta']),float(t[col])) for t in z if t['pattern']==pat and t['d']=='7'
                     and abs(float(t['phi'])-.7*float(t['theta']))<1e-8 and .009<float(t['theta'])<.13])
        x,y=np.array(both).T
        left.semilogy(x,y,marker=sym,ls=style,mfc='white' if pat=='0' else 'k',color='k',label=name)
    left.set_xlabel(r'Pair angle $\theta$ (radians)')
    left.set_ylabel('Entanglement infidelity',labelpad=1.5)
    left.set_ylim(4e-9,1.1);left.set_xlim(.005,.126)
    left.set_xticks([.02,.04,.06,.08,.10,.12])
    left.set_yticks(10.**np.arange(-8,1,2))
    left.tick_params(labelsize=8.5,direction='in')
    left.legend(loc='lower right',fontsize=8.2,frameon=False,borderpad=.15,handlelength=1.6)
    left.set_title(r'$\mathbf{a}$     Matched angles, $\phi=0.7\theta$',loc='left',fontsize=10.4)
    z=data('walsh_spread')
    for s in [.05,.1,.25,.5,1.]:
        vals=[float(a['opt'])/float(b['opt']) for a,b in zip(z[::2],z[1::2]) if float(a['spread'])==s]
        x=[5,10,25,50,100].index(round(100*s))
        right.scatter(x+np.linspace(-.17,.17,len(vals)),sorted(vals),s=8,marker='o',color='.53',linewidths=0)
        right.plot([x-.26,x+.26],[np.median(vals)]*2,color='k',lw=1.85)
    right.set_xlabel(r'Half-width of angle variation (%)')
    right.set_yscale('log')
    right.set_ylabel('Pauli error reduction factor',labelpad=1.5)
    right.set_xticks(range(5),['5','10','25','50','100'])
    right.set_xlim(-.48,4.48);right.set_ylim(10,350)
    right.set_yticks([10,30,100,300],['10','30','100','300'])
    right.tick_params(labelsize=9,direction='in')
    right.set_title(r'$\mathbf{b}$     Independent variation',loc='left',fontsize=10.4)
    fig.savefig(dest/'performance.pdf',metadata={"CreationDate":None,"ModDate":None});plt.close(fig)

if __name__=="__main__":chart()
