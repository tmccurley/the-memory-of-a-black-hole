"""Fixed decisions set by primary particles. Compare every stored Eulerian profile."""
import numpy as np, pandas as pd
from pathlib import Path
from scipy.special import ndtri
P=Path(__file__).resolve().parents[1]
z=np.load(P/'inputs/student_inputs.npz')
hist={'particle':[(z[h+'_U'],z[h+'_news']) for h in ('AA','BB')]}
for k in 'nc nf wc wf sc sf'.split():
    ab=[np.load(P/'data'/(k+h+'.npz'))['obs'] for h in 'AB']
    hist[k]=[(a[:,25],a[:,31]) for a in ab]
norm=max(hist['particle'][0][1]**2)
def avg(x,y,lo,hi):
    assert x[0]<=lo<hi<=x[-1]
    knots=np.r_[lo,x[(x>lo)&(x<hi)],hi]
    v=np.interp(knots,x,y)
    return np.sum((v[1:]**2+v[:-1]**2+v[1:]*v[:-1])*np.diff(knots))/(3*norm*(hi-lo))
rows=[]
for degree,edges in enumerate([[45,105,165,178],[45,105,135,165,178],[45,75,105,135,165,178]]):
    u=(np.array(edges)-111.5)/66.5
    Z=np.column_stack([np.diff(u**i)/(i*np.diff(u)) for i in range(1,degree+2)])
    Q=np.linalg.qr(Z,mode='complete')[0][:,degree+1:]
    for key,data in hist.items():
        vals=np.array([[avg(x,y,a,b) for a,b in zip(edges,edges[1:])] for x,y in data])
        v=vals@Q
        w=v/np.linalg.norm(v,axis=1,keepdims=True)
        if key=='particle':
            q=w[1]-w[0];q=q/np.linalg.norm(q)
        ma,mb=(v@q)*[-1,1]
        rows.append(dict(tag=key,degree=degree,theta_deg=np.degrees(np.arccos(w[0]@w[1])),marginA=ma,marginB=mb,
                         fixed95=ndtri(.95)/min(ma,mb) if min(ma,mb)>0 else np.inf))
df=pd.DataFrame(rows)
df.to_csv(P/'results'/'project.csv',index=False)
print(df[df.tag.isin(['particle','sc','sf'])].to_string(index=False))
