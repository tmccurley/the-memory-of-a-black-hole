"""Single-state checks using instrumented copies of the archived RHS. No time stepping."""
import ctypes as ct,tempfile,subprocess
from pathlib import Path
import numpy as np,pandas as pd
root=Path(__file__).resolve().parent
d=root.parent/'driven_shell'
src=(d/'src/live.cpp').read_text()
def inject(before,extra):
    global src
    assert src.count(before)==1
    src=src.replace(before,extra+'\n'+before)
# For each face transport flux of g use the current energy per unit g.
inject(' auto rhs=',r'''
 auto energy=[&](const V& flux){
   double sum=0; const int p=(gate1-i0)*nu;
   double F=1-2*m[gate1]/rad[gate1];
   for(int j=0;j<nu;j++)sum-=.5*du*(F*uc[j]+invrr[gate1]*iu[j])*(4*flux[p+j]+6*flux[rs+p+j]);
   return sum;
 };
''')
inject(' for(int i=0;i<2*rs;i++)rf[i]-=rf0[i];',r'''
 final[0]=energy(rf);final[1]=energy(rf0);
''')
inject(' inwave(q,dz.data()',r'''
 final[2]=energy(rf);
''')
inject(' if(!std::isfinite(o[1])',r'''
 final[3]=highFlux;
 final[4]=E*a[2*n+gate1]*(a[2*n+gate1]+C[gate1]*gradient(y.data()+2*n,gate1))/B[gate1];
 final[5]=m[gate1];
 final[6]=rad[gate1];
 // Differentiate m_h(state) along the actual instantaneous right hand side.
 // Re-evaluate the radial constraint only, with no limiter reevaluation.
 for (int j=0;j<2;j++){
    double step=j==0?1e-3:1e-4;
    double sum=0;
    for(int sg:{1,-1}){
        for(int i=0;i<sz;i++)tmp[i]=y[i]+sg*step*a[i];
        constraint(tmp.data(),tmp.data()+2*n,tmp[iz]);
        sum+=sg*m[gate1];
    }
    final[7+j]=sum/(2*step);
 }
 return 0;
''')
# At nt=0 both positive output strides call rhs once. Use stride 2 as a
# switch for a diagnostic without donor limiting, with the same stored state.
needle='if(positive)for(int l=0;l<2;l++){double* fr=rf.data()'
assert src.count(needle)==1
src=src.replace(needle,needle.replace("if(positive)","if(positive&&stride==1)"))
def inspect(fn,bal,lim):
    z=np.load(fn)
    nw,i0,ne=[int(z[k]) for k in ('nw','i0','ne')]
    du,h,dt=[float(z[k]) for k in ('du','h','dt')]
    u=z['u'];r=z['r'];assert i0+len(r)<=nw and int(z['closure'])==0
    v=z['final'].copy();out=np.zeros_like(v);zeros=np.zeros(1)
    assert len(v)==2*len(r)*len(u)+2*(nw+1)+2*ne+4
    assert kernel(nw,i0,len(r),len(u),0,2-lim,1.56,h,u[0]-du/2,du,dt,.000399407895,bal,0,1,
             np.ascontiguousarray(z['base']),zeros,v,out,np.zeros(40),np.zeros(10),ne,0,1,int(z['probe']),zeros)==0
    raw,equil,limited,high,em,gate,rad,d1,d2=out[:9]
    o=z['obs']
    assert abs(o[-1,10]-gate)<1e-9 and abs(high-o[-1,24])<1e-9
    assert abs(d1-d2)<1e-7
    return dict(run=fn.stem,balanced=bal,limited_on=lim,v=o[-1,0],r=rad,physical=high,electromagnetic=em,raw=raw,
        reference=equil,subtracted=raw-equil,limited=limited,dm1=d1,dm2=d2,
        reconstruction=raw-(high-em),reference_change=-equil,limiter_change=limited-(raw-equil),
        remainder=d2-limited-em,defect=d2-high)
with tempfile.TemporaryDirectory() as wd:
    p=Path(wd)
    (p/'sample.cpp').write_text(src)
    subprocess.run(['g++','-std=c++17','-O3','-shared','-fPIC',str(p/'sample.cpp'),'-o',str(p/'sample.so')],check=True)
    kernel=ct.CDLL(str(p/'sample.so')).march
    ar=np.ctypeslib.ndpointer('f8',flags='C');I=ct.c_int
    kernel.argtypes=[I]*6+[ct.c_double]*6+[I]*3+[ar]*6+[I]*4+[ar];kernel.restype=I
    samples=[d/'data'/f'{x}{s}.npz' for x in ['L1','L2','L3','nc','nf','wc','wf','sc','sf'] for s in 'AB']
    a=pd.DataFrame([inspect(f,b,l) for b in [1,0] for l in [1,0] for f in sorted((d/'starts').glob('*.npz'))+samples])
np.testing.assert_allclose(a.defect,a.reconstruction+a.reference_change+a.limiter_change+a.remainder,atol=1.e-14)
a.to_csv(root/'snapshot.csv',index=False)
print(a.pivot(index='run',columns=['balanced','limited_on'],values='defect').to_string())
print('Largest step difference',max(abs(a.dm1-a.dm2)))
