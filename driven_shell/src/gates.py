from pathlib import Path
import pandas as pd, numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parents[1];O=P/'results';O.mkdir(exist_ok=True)
def read(z):
    a=np.load(P/'data'/f'{z}.npz')
    assert bool(a['completed'])
    o=a['obs'];assert np.isfinite(o).all() and (np.diff(o[:,25])>0).all()
    return o
for tag0 in "nc nf wc wf sc sf L1 L2 L3".split():
    for side0 in "AB":
        if not (P/"data"/(tag0+side0+".npz")).is_file(): raise FileNotFoundError(tag0+side0)
def dot(x,y,t):return np.sum(np.diff(t)*(2*x[:-1]*y[:-1]+x[1:]*y[:-1]+x[:-1]*y[1:]+2*x[1:]*y[1:])/6)
def mx(x):return np.max(abs(x))
def res(o,i,j):return o[:,i]-o[0,i]-o[:,j]
src=np.load(P/'inputs/student_inputs.npz')
base=[(src[k+'_U'],src[k+'_news']) for k in ['AA','BB']]
templates={'particle':base}
for prefix in ['n','w','s']:
 for grid in 'cf':
    tag=prefix+grid
    if not all((P/'data'/f'{tag}{k}.npz').exists() for k in 'AB'):continue
    pair=[read(tag+k) for k in 'AB']
    templates[tag]=[(o[:,25],o[:,31]) for o in pair]
def compare(a,b,l,r):
    t=np.unique(np.concatenate([[l,r]]+[s[(s>l)&(s<r)] for s,y in a+b]))
    assert all(s[0]<=l and s[-1]>=r for s,y in a+b)
    A,B,X,Y=[np.interp(t,*v) for v in a+b]
    sq=lambda x: dot(x,x,t)
    dn=B-A; dp=Y-X
    return dict(EA=sq(A),EB=sq(B),D=np.sqrt(sq(dn)/sq(A)),ratio=sq(B)/sq(A),discrep=np.sqrt(sq(dn-dp)/sq(dp)),cos=dot(dn,dp,t)/np.sqrt(sq(dn)*sq(dp)))
out=[];checks=[];counts=[];joint=[]
for tag,pair in templates.items():
    for lo,hi in [(45,178),(75,105),(105,165),(165,178)]:
        out.append(dict(tag=tag,lo=lo,hi=hi,**compare(pair,base,lo,hi)))
    if tag=='particle':continue
    if tag[0]!='n':
        joint.append(dict(key=tag,ref='n'+tag[1],**compare(pair,templates['n'+tag[1]],165,178)))
    if tag[1]=='f':
        joint.append(dict(key=tag,ref=tag[0]+'c',**compare(pair,templates[tag[0]+'c'],165,178)))
    for label in 'AB':
        o=read(tag+label);n=o[0,2]
        assert abs(o[-1,0]-180)<1e-7
        for v in (110,114,120,125,130,150,165,178,180):
            a=o[np.argmin(abs(o[:,0]-v))]
            row=dict(tag=tag,history=label,v=a[0],retained=a[2]/n,edge=a[6],x=a[1],mcut=a[15],negative=a[4])
            if tag[0]!='n':
                row.update(inner=a[18]/n,other=a[19]/n,count_err=(a[2]+a[18]+a[19]-o[np.argmin(abs(o[:,0]-110)),2])/n)
            counts.append(row)
for tag in list(templates)[1:]+[f'L{j}' for j in (1,2,3)]:
    if not all((P/'data'/f'{tag}{k}.npz').exists() for k in 'AB'):continue
    a,b=[read(tag+k) for k in 'AB']
    assert np.allclose(a[:,0],b[:,0])
    for kind,i,j in [('shell',10,20),('weak',23,22)]:
        x=res(a,i,j);y=res(b,i,j)
        for v in [60,75,110,114,120,125,130,165,178,180]:
            if a[-1,0]<v-1.e-6:continue
            q=a[:,0]<=v+1.e-8
            checks.append(dict(tag=tag,kind=kind,v=v,maxA=mx(x[q]),maxB=mx(y[q]),maxdiff=mx(y[q]-x[q]),
               signed_end=(y[q]-x[q])[-1],bondi=max(mx((res(g,26,28)+g[:,29])[q]) for g in (a,b)),
               departure=a[q,1][-1],other=b[q,1][-1],min_retained=min(g[q,2][-1]/g[0,2] for g in (a,b))))
for name,records in [('powers',out),('support',counts),('residuals',checks),('cross',joint)]:
    pd.DataFrame(records).to_csv(O/(name+'.csv'),index=False)
print(pd.DataFrame(out).query('lo==165').round(6).to_string(index=False))
print(pd.DataFrame(checks).query("kind=='shell' and tag.str.startswith('L')",engine='python').to_string(index=False))
if 'sf' in templates and (P/'data/L3A.npz').exists():
    plt.rcParams.update({'font.size':8.6,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
    fig,ax=plt.subplots(1,2,figsize=(7.1,2.72))
    t=np.linspace(165,178,1001)
    for tag,sty,lbl in [('particle','-','Particles'),('sc',':','Eulerian, coarse'),('sf','--','Eulerian, fine')]:
        x,y=[np.interp(t,*v) for v in templates[tag]]
        ax[0].plot(t,y-x,sty,color='k',lw=1 if tag=='particle' else 1.35,label=lbl)
    ax[0].set(xlabel=r'Bondi time $U/M$',ylabel=r'$N_B-N_A$',xlim=[165,178])
    ax[0].axhline(0,color='.6',lw=.5)
    ax[0].legend(frameon=False,fontsize=7,loc='upper left')
    ax[0].set_title('(a)  Late probe on a common clock',loc='left',fontsize=9)
    for j,sty in [(1,':'),(2,'--'),(3,'-')]:
        a,b=[read('L'+str(j)+l) for l in 'AB'];x=abs(res(a,10,20)-res(b,10,20))
        ax[1].semilogy(a[:,0],np.maximum.accumulate(x),sty,color='k',lw=1.25,label=r'$h/M$ = '+['0.030','0.015','0.010'][j-1])
    ax[1].set_title('(b)  Fixed seed and radius',loc='left',fontsize=9)
    ax[1].set(xlabel=r'Injection time $v/M$',ylabel=r'Running max $|\mathcal{R}_B-\mathcal{R}_A|/M$',xlim=(15,75),ylim=(1e-10,1e-3))
    ax[1].legend(frameon=False,fontsize=7,loc='lower right')
    fig.tight_layout();fig.savefig(O/'extension.pdf')
transfers=[]
for tag,pair in templates.items():
    for j,hist in enumerate("AB"):
        vals=[compare(pair,base,l,r)['E'+hist]/(r-l) for l,r in [(45,105),(105,165),(165,178)]]
        e,m,l=vals
        rr=(l-e)/(m-e)
        line=dict(tag=tag,history=hist,early=e,middle=m,late=l,R=rr,cut=0.0495232108113738,decision='B' if rr>0.0495232108113738 else 'A')
        if tag!='particle':
            o=read(tag+hist);v=o[:,0];u=o[:,25]
            for k in (165,178):
                line['v'+str(k)]=np.interp(k,u,v)
                line['N'+str(k)]=np.interp(k,u,o[:,2])/o[0,2]
                if tag[0]!='n':
                    line['other'+str(k)]=np.interp(k,u,o[:,19])/o[0,2]
                    line['inner'+str(k)]=np.interp(k,u,o[:,18])/o[0,2]
        transfers.append(line)
pd.DataFrame(transfers).to_csv(O/'transfer.csv',index=False)
