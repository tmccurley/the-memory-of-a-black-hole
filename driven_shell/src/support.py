from pathlib import Path
import numpy as np, argparse, ctypes,time
from scipy.interpolate import CubicSpline
from scipy.integrate import simpson
R=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('tag');p.add_argument('pulse',choices=['A','B','zero']);p.add_argument('--grid',choices=['coarse','fine'],default='coarse');p.add_argument('--seed',type=float);p.add_argument('--closure',type=int,choices=[0,1],default=0);p.add_argument('--ne',type=int,default=241);p.add_argument('--end',type=int,default=114);p.add_argument('--dt',type=float);p.add_argument('--probe',action='store_true');p.add_argument('--start',type=int,default=0);p.add_argument('--sample-every',type=int);a=p.parse_args();z=np.load(R/'inputs'/('centerA.npz' if a.grid=='coarse' else 'finecenterA.npz'));base=np.ascontiguousarray(z['base']);seed=float(z['seed']) if a.seed is None else a.seed
r,u=z['r'],z['u'];nr,nu=len(r),len(u);nw,i0=int(z['nw']),int(z['i0']);h,du,r0=map(float,[z['h'],z['du'],z['r0']]);u0=u[0]-du/2;dt=float(z['dt']) if a.dt is None else 1/np.ceil(1/a.dt);steps_per_M=round(1/dt);nt=(a.end-a.start)*steps_per_M;stride=a.sample_every or steps_per_M;assert nt%stride==0;t=a.start+np.arange(2*nt+1)*dt/2;E=.000399407895
oldn=nr*nu
pads=((0,0),(i0,round(((9. if a.pulse=="A" else 23.94)-r0)/h)-nr-i0),(round((u0-(.065 if a.pulse=="A" else .105))/du),round(((2.05 if a.pulse=="A" else 1.10)-u0)/du)-nu))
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
iz=2*nr*nu+nw+1;sz=iz+1+a.ne+3+nw+1+a.ne;state=np.zeros(sz);state[:2*nr*nu]=(1+seed)*base.ravel();path=R/'data'/f'{a.tag}.npz';prev=None
if a.start:
 prev=f0;assert abs(prev['obs'][-1,0]-a.start)<1e-9 and int(prev['closure'])==a.closure and int(prev['ne'])==a.ne and float(prev['dt'])==dt and float(prev['seed'])==seed;state=np.r_[newphase,state0[2*oldn:]];assert state.size==sz
source=np.zeros_like(t)
if a.pulse!='zero':
 zz=np.load(R/'inputs'/f'optical_{a.pulse}.npz');mask=t<=16;source[mask]=CubicSpline(zz['t'],zz['s'])(t[mask]);source[t>16]=0
# Normalize the probe using the full input interval, independent of checkpoint schedule.
q=np.linspace(0,14,14001);norm=np.sqrt(simpson(np.sin(np.pi*q/14)**8*np.cos(2.499*q)**2,x=q));tau=t-45;ps=np.where((tau>0)&(tau<14),np.sin(np.pi*np.clip(tau/14,0,1))**4*np.cos(2.499*tau)/norm,0.) if a.probe else np.zeros_like(t)
out=np.full((nt//stride+1,40),np.nan);final=np.zeros(sz);initial=np.zeros(10);ar=np.ctypeslib.ndpointer('f8',flags='C');I=ctypes.c_int;D=ctypes.c_double
f=ctypes.CDLL(str(R/'src/pad.so')).march;f.argtypes=[I]*6+[D]*6+[I]*3+[ar]*6+[I]*4+[ar];f.restype=I
now=time.monotonic();done=f(nw,i0,nr,nu,nt,stride,r0,h,u0,du,dt,E,1,0,1,base,source,state,final,out,initial,a.ne,a.closure,1,int(a.probe),ps);out=out[np.isfinite(out[:,1])];out[:,0]+=a.start
if prev is not None:
 cols=[11,12,13,14,20,21,22,32,34,39];out[:,cols]+=prev['obs'][-1,cols];orig=prev['obs'].copy();orig[:,18:20]=0.;np.testing.assert_allclose(out[0,25:28],orig[-1,25:28],atol=1e-9);out=np.vstack([orig,out[1:]]);initial=prev['initial'].copy()
np.savez_compressed(path,obs=out,final=final,initial=initial,r=r,u=u,base=base,h=h,du=du,dt=dt,seed=seed,pulse=a.pulse,ne=a.ne,closure=a.closure,probe=a.probe,grid=a.grid,nw=nw,i0=i0,completed=done==nt)
print(a.tag,'elapsed',round(time.monotonic()-now,1),'end',out[-1,[0,1,6,7,30,31]],'seed',seed,'Bondi defect',max(abs(out[:,26]-out[0,26]+out[:,29]-out[:,28])),'complete',done==nt,flush=True)
