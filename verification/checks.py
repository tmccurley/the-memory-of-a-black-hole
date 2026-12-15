"""Independent arithmetic paths within the project. Uses original inputs. No new model fit."""
import sys,hashlib
from pathlib import Path
import numpy as np,pandas as pd
from scipy.special import roots_legendre
here=Path(__file__).resolve().parent
base=here.parent
d=base/'driven_shell';p=base/'static_shell';j=base/'jwst_nircam_sgrA'
sys.path.insert(0,str(d/'src'))
from prepare import bg,phase,g
def check(x,y,tol=1.e-9):
    np.testing.assert_allclose(x,y,rtol=tol,atol=tol)
def save(rows,key):
    df=pd.DataFrame(rows)
    df.to_csv(here/(key+'.csv'),index=False)
    print(df.to_string(index=False))

# Check the momentum measure against a local orthonormal pressure integral.
mom=[]
for rad in (4.1,4.3,4.47,4.65,4.85):
    r=np.array([rad])
    _,b,c,_,P,K=bg(r)
    q0=g.E0/4
    x,w=roots_legendre(256)
    hw=np.sqrt(q0*q0-c[0]*b[0]/rad**2)/c[0]
    u=x*hw+q0/c[0]
    n,G,*_=phase(r,u)
    P2=(G[0]*u)@w*hw
    K2=(G[0]/u)@w*hw/rad**2
    mom.append(dict(radius=rad,P=P[0],P_integrated=P2,K=K[0],K_integrated=K2,err=max(abs(P2/P[0]-1),abs(K2/K[0]-1))))
    check(P2,P[0]);check(K2,K[0])
save(mom,'normalization')

# Rebuild roots by centering out the constant and solving the scalar secant.
r=[]
for time in [60,75]:
 for grid in range(1,4):
    sol={}
    for label in 'AB':
        points=[]
        for sign in ('m','','p'):
            z=np.load(d/'data'/f'L{grid}{label}{sign}.npz')
            t,y=z['obs'][time-20:time+1,:2].T
            check(np.diff(t),1)
            v=np.exp(0.108*(t-time))
            v-=v.mean()
            points.append((float(z['seed'])*1e6,((y-y.mean())@v)/(v@v)))
        (x1,y1),(x2,y2)=next((h,k) for h,k in zip(points,points[1:]) if h[1]*k[1]<0)
        sol[label]=(x1*y2-x2*y1)/(y2-y1)
    r.append(dict(T=time,grid=grid,**sol,gap=sol['B']-sol['A']))
rr=pd.read_csv(d/'results/gaps.csv').sort_values(['T','grid'])
check([a['gap'] for a in r],rr.gap)
save(r,'transition')

# Signed overlap via two-point Gauss quadrature, exact on each piecewise quadratic integrand.
q=np.load(d/'inputs/student_inputs.npz')
part=[(q[k+'_U'],q[k+'_news']) for k in ['AA','BB']]
R=[]
for key in ['nc','nf','wc','wf','sc','sf']:
    pair=[]
    for side in 'AB':
        z=np.load(d/'data'/(key+side+'.npz'))['obs']
        pair.append((z[:,25],z[:,31]))
    knots=np.unique(np.concatenate([np.array([165.,178.])]+[t[(t>165)&(t<178)] for t,y in pair+part]))
    w=np.diff(knots)[:,None]/2
    time=knots[:-1,None]+w*(1+np.array([-1,1])/np.sqrt(3))
    a,b,h,k=[np.interp(time,t,y) for t,y in pair+part]
    dot=lambda x,y: (w*x*y).sum()
    x=b-a;y=k-h
    ratio=dot(b,b)/dot(a,a);cos=dot(x,y)/np.sqrt(dot(x,x)*dot(y,y))
    e=np.sqrt(dot(x-y,x-y)/dot(y,y))
    R.append(dict(run=key,ratio=ratio,cos=cos,relative_discrepancy=e))
    tab=pd.read_csv(d/'results/powers.csv').query('lo==165 and tag==@key').iloc[0]
    check([ratio,cos,e],[tab.ratio,tab.cos,tab.discrep])
save(R,'probe')

# Input identity and independent reconstruction from matched rows rather than the saved windows.
name='inputs/Stage52_Light_Curves.csv'
assert hashlib.sha256((j/name).read_bytes()).digest()==hashlib.sha256((p/name).read_bytes()).digest()
obs=pd.read_csv(j/name,dtype={'visit':str},low_memory=False)
obs=obs[obs.day.str.startswith('2024')].copy()
assert len(obs)==4900 and not obs.duplicated(['visit','segment','integration_number']).any()
assert all(obs[list('HUV')].notna().all())
# Residual space spanned by local third differences, not a separate polynomial least-squares fit.
M=np.diff(np.eye(6),n=3,axis=0)
proj=M.T@np.linalg.solve(M@M.T,M)
assert np.linalg.matrix_rank(proj)==3
rows=[]
for (day,t),start in zip(obs.groupby('day'),[9,24,33]):
    vals=[];votes=[]
    for k,v in t[t.grid.eq(True)].groupby('window'):
        inside=v[v.whole_sw.eq(True)&v.whole_lw.eq(True)]
        level=v.stage45_first_read_dn_s.median()
        low=level<=27000 and not (start<=k<start+8)
        if low:
            w=inside.dropna(subset=list('SHUOTF')).groupby('cell')
            if len(w)==6 and w.size().min()>=4:
                x,y=w[['S','H']].mean().values.T
                vec=np.array([-4,5,5,-5,-5,4])
                votes.append((vec@x)*(vec@y)>0)
        w=inside.dropna(subset=list('SHOUV')).groupby('cell')
        if len(w)!=6 or w.size().min()<4: continue
        a=w[['S','H']].mean().values
        h=proj@a
        m=a-h-a.mean(axis=0)
        vals.append(dict(win=k,low=low,high=level>30000,ids=w.size().sum(),C=h.T@h,Q=m.T@m))
    hi=[z for z in vals if z['high']];lo=[z for z in vals if z['low']]
    XX=YY=XY=den=loss=0.
    for z in hi:
        q=[v['Q'] for v in lo if abs(v['win']-z['win'])>=4]
        assert len(q)>=2
        smooth=sum(q)
        b=max(0,smooth[0,1]/smooth[0,0])
        (a,c),(_,f)=z['C']
        XX+=a;XY+=c;YY+=f;den+=a*b;loss+=f-2*b*c+a*b*b
    rows.append(dict(day=day,complete=len(vals),votes=sum(votes),eligible=len(votes),low=len(lo),bright=len(hi),
     n=sum(v['ids'] for v in hi),r=XY/np.sqrt(XX*YY),fitted=XY/XX,transferred=den/XX,rho=XY/den,gain=100*(1-loss/YY)))
save(rows,'observations')
assert [k['votes'] for k in rows]==[18,24,20]
assert [k['n'] for k in rows]==[69,404,532]
check([z['rho'] for z in rows],[.635,.627,.408],.00045)
check(rows[2]['rho'],.40776858700513)
# A check of the static experiment on the source and field blocks.
tab=pd.read_csv(p/'results/flare_blocks.csv')
assert len(tab)==48 and tab.groupby(['day','block']).ngroups==24
profiles=pd.read_csv(p/'results/flare_profiles.csv')
records=[]
for (day,block),x in profiles.groupby(['day','block']):
    origin=obs[obs.day==day].iloc[block*192:(block+1)*192]
    check(origin.sw_mid_s,x.t0)
    ok=origin[['S','T','S_err','T_err']].notna().all(axis=1).to_numpy()
    assert np.array_equal(x.keep,ok)
    ts=x.local_s.to_numpy()[ok]
    z=ts/ts.max()
    V=np.c_[np.ones(len(z)),z,z*z]
    y=x[['vacuum','shell']].to_numpy()[ok]
    tr=y-V@np.linalg.lstsq(V,y,rcond=None)[0]
    normalized=tr/np.linalg.norm(tr,axis=0)
    for key in 'ST':
        lab=origin[key].to_numpy()[ok,None]+y
        clean=lab-V@np.linalg.lstsq(V,lab,rcond=None)[0]
        scores=(normalized.T@clean)
        flags=np.argmax(scores,axis=0)==np.arange(2)
        records.append(dict(day=day,block=block,key=key,n=len(z),vacuum=int(flags[0]),shell=int(flags[1]),accuracy=flags.mean()))
r=pd.DataFrame(records).sort_values(['day','block','key'])
tab=tab.sort_values(['day','block','key'])
check(r[['n','vacuum','shell']].values,tab[['n','vacuum_correct','shell_correct']].values)
r.to_csv(here/'paired_flares.csv',index=False)
print('Correct labels',r.groupby('key')[['vacuum','shell']].sum().sum(axis=1))
print('Date-weighted',r.groupby(['key','day']).accuracy.mean().groupby(level=0).mean())
