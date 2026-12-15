"""Compare instantaneous constraint derivatives and independently reconstructed physical flux."""
from pathlib import Path
import numpy as np,pandas as pd
P=Path(__file__).resolve().parent
x=pd.read_csv(P/'scA_path.csv')
y=pd.read_csv(P/'scB_path.csv')
key=['v','balanced','limited_on']
s=x.merge(y,on=key,suffixes=('_A','_B'),validate='one_to_one').sort_values(key)
assert len(s)==284 and all(s.groupby('v').size()==4)
s['delta']=s.defect_B-s.defect_A
o=[np.load(P.parent/'driven_shell/data'/('sc'+k+'.npz'))['obs'] for k in 'AB']
def residual(a,v):
    row=a[np.argmin(abs(a[:,0]-v))]
    assert abs(row[0]-v)<1.e-7
    return row[10]-a[0,10]-row[20]
def actual(t):return residual(o[1],t)-residual(o[0],t)
rows=[]
for start,end in [(110,125),(125,165),(165,178),(110,178),(110,180)]:
    for (b,l),z in s[s.v.between(start,end)].groupby(key[1:]):
        d=z.delta.to_numpy()
        assert len(d)==end-start+1
        area=np.trapezoid(d,z.v)
        rows.append(dict(start=start,end=end,subtraction=b,limiter=l,integral=area,
            min_rate=d.min(),max_rate=d.max(),max_step_change=np.max(abs(z.dm1_B-z.dm2_B)+abs(z.dm1_A-z.dm2_A)),
            production_change=actual(end)-actual(start)))
f=pd.DataFrame(rows)
f.to_csv(P/'balance.csv',index=False)
print(f.to_string(index=False))
rate=s.pivot(index='v',columns=key[1:],values='delta')
rate.columns=['neither','only_limiter','only_subtraction','production']
rate['interaction']=rate.production-rate.only_limiter-rate.only_subtraction+rate.neither
rate['production_residual']=[actual(t) for t in rate.index]
rate.to_csv(P/'rates.csv')
print(rate.loc[[110,115,125,145,165,178,180]])
