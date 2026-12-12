"""Optional figure. Floating-point interpolation for illustration only."""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parent))  # sibling imports under python -I
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import csv
from pathlib import Path
from binary import at,base
from phase import p
from rounding import HI,LO

root=Path(__file__).resolve().parents[1]
def frequency(x,k,B):
    z=np.exp(25*x)
    i,j=[(25*h,z**h-1,B[h]/2000*z**h,z**h-1) for h in [k,k+1]]
    if base(i,j)[2]>=0:return 0
    if base(j,i)[2]>=0:return 1
    # Bisection of the one-sided slope using a truncated derivative.
    J,g,R=base(i,j)
    n,_,b,_=i
    t,_,c,_=j
    L,U=0.,1.
    kk=np.arange(1,61)
    for _ in range(23):
        u=(L+U)*.5
        r=1/u-1
        h=np.floor(kk*r)
        A=R+g*g*np.sum((c**(kk-1))*(b**h)*((b-1)*(kk*t+n*h)-n))*(-1/n)
        if A>0: U=u
        else: L=u
    return (L+U)/2

if __name__=='__main__':
    with open(root/'data/rounding.csv') as f: box=list(csv.DictReader(f))
    fig,ax=plt.subplots(1,3,figsize=(10,2.73),sharey=True)
    for u,k in enumerate((14,15,16)):
        left=float(box[2*u]['alpha_min_approx'])*1000
        right=float(box[2*u+1]['alpha_max_approx'])*1000
        x=np.linspace(left-.04,right+.04,461)
        a=ax[u]
        for B,color,label in [({k:HI[k],k+1:LO[k+1]},'#B64930','Earlier switch'),({k:LO[k],k+1:HI[k+1]},'#855098','Later switch'),({h:p[h]*2 for h in p},'#006763','Printed rates')]:
            y=[frequency(t/1000,k,B) for t in x]
            a.plot(x,y,color=color,lw=2.2 if color=='#006763' else 1.35,label=label)
        a.set_title(f'{25*k} and {25*(k+1)} bits',loc='left',fontsize=11,fontweight='semibold',color='#203440')
        a.set_xlim(x[0],x[-1]);a.set_ylim(-.04,1.04);a.set_yticks([0,.5,1])
        a.spines[['right','top','left']].set_visible(False)
        a.spines['bottom'].set_color('#809395')
        a.grid(axis='y',color='#D2DBDC',linewidth=.7)
        a.tick_params(labelsize=9,length=2,color='#687B7D')
        a.locator_params(axis='x',nbins=4)
    ax[0].set_ylabel('Share of longer blocks',fontsize=10)
    fig.subplots_adjust(top=.86,bottom=.32,left=.062,right=.979,wspace=.12)
    fig.text(.52,.156,r'Penalty parameter  $1000\,\alpha$',ha='center',fontsize=10)
    h,l=ax[0].get_legend_handles_labels()
    fig.legend([h[2],h[0],h[1]],[l[2],l[0],l[1]],loc='lower center',ncol=3,frameon=False,fontsize=9)
    fig.savefig(root/'data/frequencies.pdf',bbox_inches='tight',pad_inches=.04)
