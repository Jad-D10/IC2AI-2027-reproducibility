"""Plot frozen pooled estimates and marginal intervals from the summary tables."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import csv,argparse
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
from matplotlib.transforms import blended_transform_factory as transform
import numpy as np

def load(path):
    with path.open() as f:
        return {(r['panel'],int(r['delay_ms']),r['arm'],r['contrast']):r
                for r in csv.DictReader(f) if r['law']=='all'}
def plot(source,n):
    direct=load(source/'contrasts.csv')
    effect=load(source/'interactions.csv')
    fig,axes=plt.subplots(3,3,figsize=(12.4,9.4))
    fig.subplots_adjust(left=.147,right=.966,bottom=.123,top=.834,hspace=.60,wspace=.23)
    ink='#152b40'; gray='#586b7a'; colors=['#a05c30','#007477']
    fig.text(.043,.954,'RQ2   /   Nominal hover screening',size=19,weight='bold',color=ink)
    fig.text(.043,.914,f'{n} paired splits   •   483 proposals per fit   •   Six laws   •   96 cases in each reused panel',size=11,color=gray)
    fig.legend([Line2D([],[],marker=m,color=c,linestyle='-',lw=1.5,ms=5) for m,c in zip(('s','o'),colors)],
               ['Original','Screened'],ncol=2,frameon=False,loc='upper right',
               bbox_to_anchor=(.973,.984),labelcolor=ink,fontsize=11)
    for i,label in enumerate(('P:R/P','R:R/P','fit:R')):
        for j,metric in enumerate(('B','V','X')):
            ax=axes[i,j]
            if j==2:
                continue
            draw(ax,direct,label,metric,colors,ink,gray,first=j==0)
            if i==0:
                ax.set_title(['Tracking benefit (%)','Command variation change (%)'][j],
                             size=11,loc='left',color=ink,pad=12,weight='bold')
            if j==0:
                ax.text(-.42,1.014 if i==0 else 1.10,
                        ['R/P test\nP tuning','R/P test\nR tuning','R/P tuning\nR test'][i],
                        transform=ax.transAxes,size=10,color=ink,weight='bold',va='bottom')
        ax=axes[i,2]
        draw(ax,direct,label,'X',colors,ink,gray,False)
        if i==0:
            ax.set_title('Command displacement change (%)',size=11,loc='left',color=ink,pad=12,weight='bold')
    fig.text(.042,.047,'Positive tracking benefit means lower error. Positive activity changes mean larger V or X. Bars show crossed 95% intervals.',
             color=gray,size=10)
    fig.text(.042,.023,'Each estimate uses pairwise completions. See EVIDENCE.md for stop counts and the common four-cell interaction.',color=gray,size=10)
    fig.savefig(source/'paired.png',dpi=165)
    plt.close(fig)
    fig,axes=plt.subplots(1,3,figsize=(11.75,4.20))
    fig.subplots_adjust(left=.094,right=.969,bottom=.256,top=.685,wspace=.24)
    fig.text(.034,.889,'Does tuning change the allocator benefit?',size=17,weight='bold',color=ink)
    fig.text(.034,.803,f'Common completions of all four P and R trajectories   •   {n} splits   •   Exploratory reuse of A and B',size=10.5,color=gray)
    fig.legend([Line2D([],[],marker=m,color=c,linestyle='-',lw=1.5,ms=5) for m,c in zip(('s','o'),colors)],
               ['Original','Screened'],ncol=2,frameon=False,loc='upper right',bbox_to_anchor=(.978,.973),labelcolor=ink)
    for j,(key,title) in enumerate(zip(('P_B','R_B','I'),('R/P after P tuning (%)','R/P after R tuning (%)','Interaction (pp)'))):
        ax=axes[j]
        draw(ax,effect,'I_R',key,colors,ink,gray,first=j==0)
        ax.set_title(title,loc='left',fontsize=11,color=ink,weight='bold',pad=10)
    fig.text(.034,.091,'Positive R/P means lower tracking error with R. The interaction is the R-trained benefit minus the P-trained benefit.',
             size=10,color=gray)
    fig.text(.034,.039,'Means of within-split medians with 95% crossed bootstrap intervals. The panels share fits. Stops are reported separately.',size=10,color=gray)
    fig.savefig(source/'interaction.png',dpi=175)
    plt.close(fig)

def draw(ax,table,label,k,colors,ink,gray,first):
    names=[]
    ax.axhspan(1.5,3.50,facecolor='#f2f5f7',zorder=-3)
    ax.axvline(0,lw=1.05,color='#8294a1',zorder=0)
    for y,(p,d) in enumerate([('B',8),('A',8),('B',0),('A',0)]):
        names.append(f'{p}    {d} ms')
        for z,(arm,m) in enumerate(zip(('baseline','screened'),('s','o'))):
            r=table[p,d,arm,label]
            center,lo,hi=(float(r[k+s]) for s in ('','_lo','_hi'))
            if np.isfinite([center,lo,hi]).all():
                position=y+.135*(1-2*z)
                ax.plot([lo,hi],[position]*2,lw=1.65,color=colors[z],solid_capstyle='round')
                ax.plot(center,position,m,color=colors[z],mec='white',mew=.65,ms=6.4)
    ax.set_ylim(-.5,3.5)
    ax.set_yticks(range(4),names if first else ['']*4)
    ax.xaxis.set_major_locator(MaxNLocator(nbins=5))
    ax.tick_params(axis='both',labelsize=9,length=0,pad=6,labelcolor=gray)
    ax.set_axisbelow(True)
    ax.xaxis.grid(True,color='#d8e0e5',lw=.6)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.margins(x=.08)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('tables',type=Path)
    parser.add_argument('--splits',type=int,choices=(3,20),required=True)
    opt=parser.parse_args()
    plot(opt.tables,opt.splits)
