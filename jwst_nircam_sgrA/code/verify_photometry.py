from pathlib import Path
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parents[1]; O=P/'outputs'
a=pd.read_csv(O/'order_scores.csv')
a=a[(a.state=='low') & a.used]
assert len(a)==72 and a.available.sum()==2394
d=pd.read_csv(O/'matched_cells.csv')
votes=[]
for z in a.itertuples():
 w=d[(d.day==z.day)&(d.window==z.window)].sort_values('j')
 c=lambda x:4*(x[5]-x[0])+5*(x[1]+x[2]-x[3]-x[4])
 left,right=[c(w[key].values) for key in ['S','H']]
 assert (left*right>0)==z.SH
 votes.append((z.day,z.window,left,right))
print(a.groupby('day').SH.agg(['sum','size','mean']))
assert a.SH.sum()==62
# New check from older cell means and published window memberships.
def dot(x,y):return np.sum(x*y)
def project(v):
 q=np.arange(6)
 return v-np.polynomial.polynomial.polyval(q,np.polynomial.polynomial.polyfit(q,v,2))
def corr(x,y):return dot(x,y)/np.sqrt(dot(x,x)*dot(y,y))
s=pd.read_csv(P/'ancillary/51/cells.csv')
w=pd.read_csv(P/'ancillary/52/windows.csv')
assert s[s['sample']=='OA'].shape[0]>0
for day,run in zip(sorted(a.day.unique()),[9,24,33]):
 z=s[(s.day==day)&(s['sample']=='OA')&~s.window.between(run,run+7)].sort_values(['window','cell'])
 sets=[h for _,h in z.groupby('window') if len(h)==6 and h[['SW','A','O']].notna().all().all() and h.n.min()>=4]
 x,y,v=[np.concatenate([project(h[k].values) for h in sets]) for k in ['SW','A','O']]
 print('A, O',day,len(sets),corr(x,y),corr(x,v))
 ref=pd.read_csv(P/'ancillary/51/paired.csv')
 dr=ref[(ref['sample']=='OA')&(ref.subset=='outside')&(ref.day==day)&(ref.contrast=='A-O')].dr.item()
 assert abs(corr(x,y)-corr(x,v)-dr)<1e-9
z=w[(w.day=='2024-04-07')&(w['sample']=='radial')&w.used&(w.x=='S')&(w.y=='H')]
hi=z[z.high_test];lo=z[z.low_train]
print(len(hi),len(lo))
bf=hi.K.sum()/hi.E1.sum()
bs=lambda k:k.smoothK.sum()/k.smoothE1.sum()
be=np.average(hi.beta,weights=hi.E1)
r=hi.K.sum()/np.sqrt(hi.E1.sum()*hi.E2.sum())
print('Bright April 7',hi.ids.sum(),r,bf,be,bf/be,bf/bs(hi),bs(hi)/bs(lo))
assert hi.ids.sum()==532 and abs(bf/be-.407769)<1e-6
plt.rcParams.update({'font.size':9,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
f,(u,v)=plt.subplots(1,2,figsize=(7,2.85),gridspec_kw={'width_ratios':[1.2,1]})
for j,(day,k) in enumerate(a.groupby('day')):
 u.scatter(k.S_q,k.H_q,marker=['o','s','^'][j],s=17,edgecolors='k',facecolors=['k','white','0.64'][j],lw=.75,label=['Mar 21','Apr 5','Apr 7'][j])
u.axhline(0,color='0.4',lw=.7);u.axvline(0,color='0.4',lw=.7)
u.set(xlabel='Short contrast ($\\mu$Jy)',ylabel='Long contrast ($\\mu$Jy)');u.legend(fontsize=7,frameon=False,loc='upper left',handletextpad=.2)
b=pd.read_csv(O/'paired_blocks.csv');b=b[b.state=='low'].set_index('test')
tests=['SH','SU','SO','SF','TH','SH_six']
for j,key in enumerate(tests):
 row=b.loc[key];v.plot([row.low,row.high],[j,j],'k-',lw=1.2)
 v.plot(row.equal_date,j,'ks' if j==5 else 'ko',mfc='white' if j in (3,4) else 'k',ms=5)
v.set_yticks(range(6),['S / H','S / U','S / O','S / F','T / H','S / H (six)']);v.invert_yaxis()
v.axvline(.5,color='0.35',lw=1,ls='--');v.set(xlim=(.30,1.02),xlabel='Equal-date agreement')
u.set_title('(a)  Matched low-count windows',loc='left',fontsize=9)
v.set_title('(b)  Reversal test',loc='left',fontsize=9)
f.tight_layout();f.savefig(O/'order.pdf')
