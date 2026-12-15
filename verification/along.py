"""Recreate the two final coarse trajectories. Sample their RHS without advancing altered states."""
from pathlib import Path
import sys,os,shutil,subprocess,tempfile
import pandas as pd,numpy as np
here=Path(__file__).resolve().parent
d=here.parent/'driven_shell'
side=sys.argv[1];assert side in 'AB' and len(side)==1
label='sc'+side
with tempfile.TemporaryDirectory() as dirname:
    tmp=Path(dirname)
    for sub in ['src','data']: (tmp/sub).mkdir()
    for sub in ['inputs','starts']: (tmp/sub).symlink_to(d/sub)
    # Diagnostic copies at integer times. Restore the input convention (G,N)
    # only in a separate buffer. Do not restart or change the trajectory.
    text=(d/'src/padded.cpp').read_text()
    needle='if(t%stride==0){rhs'
    assert text.count(needle)==1
    (tmp/'src/tap.cpp').write_text(text.replace(needle,r'''
 if(t%125==0){
    V copy=y; untransform(copy.data());
    char filename[64]; std::snprintf(filename,64,"state%d",110+t/125);
    FILE *out=std::fopen(filename,"wb");
    auto count=std::fwrite(copy.data(),sizeof(double),copy.size(),out);
    std::fclose(out);
    if(count!=copy.size())return -1;
 }
 '''+needle))
    shutil.copyfile(d/'src/support.py',tmp/'src/support.py')
    def run(args):
        subprocess.run(args,cwd=tmp,check=True)
    run(['g++','-O3','-march=native','-std=c++17','-shared','-fPIC','src/tap.cpp','-o','src/pad.so'])
    run([sys.executable,'src/support.py',label,side,'--probe','--sample-every','5','--start','110','--end','180'])
    aa=np.load(tmp/'data'/(label+'.npz'))
    bb=np.load(d/'data'/(label+'.npz'))
    assert aa['completed'] and abs(float(aa['dt'])-.008)<1e-12
    err=np.max(abs(aa['obs']-bb['obs']))
    print('Max absolute diagnostic discrepancy',err,flush=True)
    np.testing.assert_allclose(aa['obs'],bb['obs'],rtol=1.e-7,atol=1.e-8)
    np.testing.assert_allclose(aa['final'],bb['final'],rtol=1.e-7,atol=1.e-8)
    info={key:aa[key] for key in ['nw','i0','ne','du','h','dt','u','r','closure','probe','base']}
    samples=[]
    obs=aa['obs']
    for tick in range(110,181):
        j=np.argmin(abs(obs[:,0]-tick))
        assert abs(obs[j,0]-tick)<1.e-8
        s=np.fromfile(tmp/f'state{tick}',dtype=np.float64)
        samples.append(tmp/(label+str(tick)+'.npz'))
        np.savez(samples[-1],obs=obs[j:j+1],final=s,**info)
    # face.py defines the one-state RHS evaluation.
    code=(here/'face.py').read_text().split('    samples=[d/')[0]
    ns=dict(__file__=str(here/'face.py'),states=samples)
    exec(compile(code+'\n    table=pd.DataFrame([inspect(f,b,l) for b in [1,0] for l in [1,0] for f in states])\n','snapshot_driver','exec'),ns)
    t=ns['table']
    t['trajectory_error']=err
    t.to_csv(here/(label+'_path.csv'),index=False)
    print(label,len(t),'state checks')
