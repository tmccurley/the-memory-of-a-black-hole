from pathlib import Path
import numpy as np
P=Path(__file__).resolve().parents[1]
s=(P/'src/diagnostic.cpp').read_text()
# Replace two optional limiter diagnostics by two independent number flux counters.
i=s.index(' inwave(q,dz.data()')
s=s[:i]+'''
 di[4]=di[5]=0;
 for(int l=0;l<2;l++){
   for(int j=0;j<nu;j++){di[4]-=du*rf[l*rs+j];di[5]+=du*rf[l*rs+nr*nu+j];}
   for(int i=0;i<nr;i++)di[5]+=h*(uf[l*us+i*(nu+1)+nu]-uf[l*us+i*(nu+1)]);
 }
''' +s[i:]
(P/'src/padded.cpp').write_text(s)
a=(P/'src/run.py').read_text().replace('src/live.so','src/pad.so')
i=a.index('iz=2*nr')
a=a[:i]+'''oldn=nr*nu
pads=((0,0),(i0,round((15.5-r0)/h)-nr-i0),(round((u0-.12)/du),round((1.1-u0)/du)-nu))
def pad(x):
 return np.pad(x.reshape(2,nr,nu),pads).ravel()
f0=np.load(R/'starts'/('dense'+('fine' if a.grid=='fine' else '')+a.pulse+'.npz'))
assert a.start==110 and a.probe and seed==float(f0['seed']) and dt==float(f0['dt'])
state0=f0['final']
newphase=pad(state0[:2*oldn])
base=pad(base)
u0-=pads[2][0]*du
i0=0
nr+=sum(pads[1]);nu+=sum(pads[2])
r=r0+h*(.5+np.arange(nr));u=u0+du*(.5+np.arange(nu))
print(a.tag,nr,nu,r[0],r[-1],u[0],u[-1],flush=True)
''' +a[i:]
a=a.replace("prev=np.load(path);","prev=f0;").replace("state=prev['final'].copy()","state=np.r_[newphase,state0[2*oldn:]];assert state.size==sz")
a=a.replace('cols=[11,12,13,14,18,19,20','cols=[11,12,13,14,20').replace("out=np.vstack([prev['obs'],out[1:]])","orig=prev['obs'].copy();orig[:,18:20]=0.;np.testing.assert_allclose(out[0,25:28],orig[-1,25:28],atol=1e-9);out=np.vstack([orig,out[1:]])")
(P/'src/expanded.py').write_text(a)
