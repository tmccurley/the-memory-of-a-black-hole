"""Post-inspection switch check against both archived histories and fixed particle directions."""
from pathlib import Path
import pandas as pd,numpy as np
from scipy.special import ndtri
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parent
D=P.parent/'driven_shell'
z=np.load(D/'inputs/student_inputs.npz')
hist={'particle':[(z[h+'_U'],z[h+'_news']) for h in ('AA','BB')]}
norm=max(hist['particle'][0][1]**2)
runs={key:[np.load(P/('switch_'+side+'.npz') if key=='switch' else D/'data'/(key+side+'.npz'))['obs'] for side in 'AB'] for key in ('sc','sf','switch')}
res=lambda o:o[:,10]-o[0,10]-o[:,20]
weak=lambda o:o[:,23]-o[0,23]-o[:,22]
phys=[]
for tag,pair in runs.items():
    a,b=pair;hist[tag]=[(o[:,25],o[:,31]) for o in pair]
    for t in (110,125,165,178,180):
        v=a[:,0];k=v<=t+1e-9
        rec=dict(tag=tag,requested=t,last_sample=v[k][-1])
        for code,f in [('defect',res),('weak',weak)]:
            y=f(b)-f(a)
            rec.update({code:y[k][-1],code+'_max':max(abs(y[k])),code+'_since110':y[k][-1]-y[np.argmin(abs(v-110))]})
        for h,o in zip('AB',pair):
            x=o[k][-1]
            rec[h+'_global_max']=max(abs(o[k,26]-o[0,26]-o[k,28]+o[k,29]))
            rec[h+'_max_negG']=max(o[k,5])
            for i,f in [(2,'remaining'),(18,'inner'),(19,'other')]:
                rec[h+'_'+f]=x[i]/o[0,2]
            rec[h+'_max_individual']=max(abs(res(o)[k]))
        phys.append(rec)
df=pd.DataFrame(phys);df.to_csv(P/'continuations.csv',index=False)
print(df.query('requested==178').T.to_string())
def evaluate(knots):
    w=np.diff(knots)[:,None]/2
    times=knots[:-1,None]+w*(1+np.array([-1,1])/np.sqrt(3))
    assert all(x[0]<=knots[0] and x[-1]>=knots[-1] for f in hist.values() for x,y in f)
    return w,{k:np.stack([np.interp(times,x,y) for x,y in series]) for k,series in hist.items()}
def sample(start,end):
    knots=np.unique(np.concatenate([np.array([start,end])]+[x[(x>start)&(x<end)] for pair in hist.values() for x,y in pair]))
    return evaluate(knots)
out=[]
for left,right in [(45,178),(45,105),(105,165),(165,178)]:
    w,f=sample(left,right)
    dot=lambda x,y:np.sum(w*x*y)
    amp=lambda x:np.sqrt(dot(x,x))
    for k,(a,b) in f.items():
        q=b-a
        d=dict(tag=k,start=left,end=right,EA=dot(a,a),EB=dot(b,b),ratio=dot(b,b)/dot(a,a),D=amp(q)/amp(a))
        for label in ['sc','particle']:
            v=f[label][1]-f[label][0]
            d['rel_'+label]=amp(q-v)/amp(v)
            d['cos_'+label]=dot(q,v)/amp(q)/amp(v)
        out.append(d)
s=pd.DataFrame(out);s.to_csv(P/'response.csv',index=False)
print(s.query('start==165').to_string(index=False))
scores=[]
for deg,edges in enumerate([[45,105,165,178],[45,105,135,165,178],[45,75,105,135,165,178]]):
    rates={k:[] for k in hist}
    for l,r in zip(edges,edges[1:]):
        w,f=sample(l,r)
        for k in f:rates[k].append((w*f[k]**2).sum(axis=(1,2))/(norm*(r-l)))
    x=np.array(edges,dtype=float)/100
    z=np.column_stack([np.diff(x**j)/np.diff(x)/j for j in range(1,deg+2)])
    u=np.linalg.svd(z,full_matrices=True)[0][:,deg+1:]
    mu=u.T@rates['particle']
    mu/=np.linalg.norm(mu,axis=0)
    q=mu[:,1]-mu[:,0];q/=np.linalg.norm(q)
    for k,val in rates.items():
        ma,mb=(q@u.T@val)*[-1,1]
        d=dict(tag=k,background_degree=deg,A=ma,B=mb,required=ndtri(.95)/min(ma,mb) if min(ma,mb)>0 else np.inf)
        if deg==0:
            a,b,c=np.array(val);d['R_A'],d['R_B']=(c-a)/(b-a)
        scores.append(d)
s=pd.DataFrame(scores);s.to_csv(P/'frozen.csv',index=False)
print(s.to_string(index=False))
assert (s.query("tag=='switch'").A.to_numpy()>0).tolist()==[True,False,False]
assert s.query("tag=='switch'").B.min()>0
np.testing.assert_allclose(df.query("tag=='switch' and requested==178").defect_since110,[0.0001505968151],atol=1e-7)
target=pd.read_csv(P/'response.csv').query('start==165 and tag=="switch"').iloc[0]
np.testing.assert_allclose([target.ratio,target.rel_sc],[2.036463317,0.00070652829],rtol=0,atol=1e-6)
plt.rcParams.update({'font.size':8.5,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
fig,(a,b)=plt.subplots(1,2,figsize=(7.05,2.68))
for k,ls,label in [('sc','-','Original coarse'),('switch','--','Modified coarse')]:
    v=runs[k][0][:,0];y=res(runs[k][1])-res(runs[k][0])
    j=np.argmin(abs(v-110))
    a.plot(v[j:],abs(y[j:]-y[j]),ls,color='k',lw=1.25,label=label)
a.set(xlim=(110,178),yscale='log',ylim=(1e-7,1.),xlabel=r'Advanced time $v/M$',ylabel=r'$|\Delta\mathcal{R}(v)-\Delta\mathcal{R}(110M)|/M$')
a.legend(loc='lower right',frameon=False,fontsize=7)
a.set_title('(a)  Local mass balance after restart',loc='left',fontsize=9)
tt=np.linspace(165,178,1800)
def contrast(k):
    x,y=[np.interp(tt,t,g) for t,g in hist[k]]
    return y-x
original=contrast('sc')
effect=contrast('switch')-original
b.plot(tt,original,'-',lw=1.1,label='Original coarse',color='k')
b.plot(tt,500*effect,'--',lw=1.1,label=r'$500\times$ (modified $-$ original)',color='k')
b.set(xlim=(165,178),xlabel=r'Bondi time $U/M$',ylabel=r'$N_B-N_A$')
b.legend(loc='upper left',frameon=False,fontsize=7)
b.set_title('(b)  Late difference of the two fields',loc='left',fontsize=9)
fig.tight_layout()
fig.savefig(P/'restart.pdf',metadata={'CreationDate':None,'ModDate':None})
