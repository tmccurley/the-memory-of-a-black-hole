"""Root and fixed-decision sensitivity. No confidence intervals."""
from pathlib import Path
import pandas as pd,numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
O=Path(__file__).resolve().parents[1]/'results'
a=pd.read_csv(O/'gaps.csv').query('T==75').sort_values('grid')
z=pd.read_csv(O/'project.csv')
plt.rcParams.update({'font.size':8.6,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
fig,(l,r)=plt.subplots(1,2,figsize=(7.1,2.65))
for j,row in enumerate(a.itertuples()):
    l.plot([row.A,row.B],[j,j],'k-',lw=1)
    l.plot(row.A,j,'ko',ms=4)
    l.plot(row.B,j,'ko',ms=4,mfc='white')
    l.text((row.A+row.B)/2,j+.10,f'{row.gap:.3f}',fontsize=8,ha='center')
l.set(xlabel=r'Fitted seed $10^6d$',yticks=[0,1,2],yticklabels=['0.030','0.015','0.010'],ylim=(-.35,2.65),xlim=(-190.6,-185.4),ylabel=r'$h/M$')
l.plot([],[],'ko',ms=4,label='A');l.plot([],[],'ko',ms=4,mfc='white',label='B')
l.legend(loc='upper left',ncol=1,frameon=False,fontsize=7)
l.set_title(r'(a)  Transition intervals at $75M$',fontsize=9,loc='left')
r.axhline(0,color='.55',lw=.8)
for tag,mark,sty,lab in [('particle','o','-','Particles'),('sc','^',':','Coarse'),('sf','s','--','Fine')]:
    w=z[z.tag==tag].sort_values('degree')
    r.plot([0,1,2],w[['marginA','marginB']].min(axis=1)*1e3,linestyle=sty,marker=mark,lw=1.15,color='k',mfc='white' if tag!='particle' else 'black',ms=4.5,label=lab)
r.set(ylabel=r'Smaller signed margin ($10^{-3}$)',xticks=[0,1,2],xticklabels=['Constant','Linear','Quadratic'],xlabel='Background',ylim=(-1.52,3.22),xlim=(-.15,2.15))
r.legend(loc='lower left',frameon=False,fontsize=7,handlelength=1.8,handletextpad=.4)
r.set_title('(b)  Fixed particle decision rule',fontsize=9,loc='left')
fig.tight_layout()
fig.savefig(O/'sensitivity.pdf')
