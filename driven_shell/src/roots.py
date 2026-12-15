"""Compare fitted roots, not first exits. Knot time in units of M."""
from pathlib import Path
import numpy as np
import pandas as pd
P=Path(__file__).resolve().parents[1]
s=[];rr=[];xx=[]
d0=-187.60127683445322 # ppm
for j in range(1,4):
 for t in [60,75]:
  for side in 'AB':
   x=[];y=[]
   for ending,offset in zip(['m','','p'],[-3.,0.,3.]):
    tag=f'L{j}'+side+ending
    z=np.load(P/'data'/(tag+'.npz'))
    assert z['completed'] and not z['probe'] and str(z['pulse'])==side
    d=float(z['seed'])*1e6
    assert abs(d-d0-offset)<1e-8
    v=z['obs'][:,0]
    assert abs(v[-1]-75)<1e-8
    k=np.abs(v-t+10)<=10+1e-8
    assert k.sum()==21
    mat=np.column_stack([np.ones(21),np.exp(0.108*(v[k]-t))])
    a,b=np.linalg.lstsq(mat,z['obs'][k,1],rcond=None)[0]
    s.append(dict(tag=tag,grid=j,history=side,T=t,seed_ppm=d,offset=a,growing=b))
    x.append(d-d0);y.append(b)
   i=np.flatnonzero(np.array(y[1:])*np.array(y[:-1])<0)
   assert len(i)==1 and np.all(np.diff(y)<0),(j,side,t,x,y)
   i=i.item()
   slope=(y[i+1]-y[i])/(x[i+1]-x[i])
   root=x[i]-y[i]/slope
   roots=np.polynomial.Polynomial.fit(x,y,2).roots()
   q=[float(v.real) for v in roots if abs(v.imag)<1e-9 and x[i]<=v.real<=x[i+1]]
   assert len(q)==1
   rr.append(dict(grid=j,T=t,history=side,root=d0+root,quadratic=d0+q[0],slope=slope*1e6))
  aa,bb=rr[-2:]
  xx.append(dict(grid=j,T=t,h=.03/j,A=aa['root'],B=bb['root'],gap=bb['root']-aa['root'],gap_quad=bb['quadratic']-aa['quadratic']))
for name,table in [('fits',s),('roots',rr),('gaps',xx)]:
 pd.DataFrame(table).to_csv(P/'results'/(name+'.csv'),index=False)
print(pd.DataFrame(xx).to_string(index=False))
