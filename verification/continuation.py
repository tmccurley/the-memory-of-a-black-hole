"""Post-inspection, coarse-only sensitivity. Preserve archived branches and all other settings."""
from pathlib import Path
import sys,os,shutil,subprocess,tempfile
import pandas as pd,numpy as np
here=Path(__file__).resolve().parent
d=here.parent/'driven_shell'
side=sys.argv[1];assert side in 'AB' and len(side)==1
label='sc'+side
with tempfile.TemporaryDirectory() as dirname:
    tmp=Path(dirname)
    for sub in ['src','data']:(tmp/sub).mkdir()
    for sub in ['inputs','starts']:(tmp/sub).symlink_to(d/sub)
    # Only the balanced flag on re-entry changes. Keep the reference data, seed and field state.
    text=(d/'src/support.py').read_text()
    needle='dt,E,1,0,1,base,source'
    assert text.count(needle)==1
    (tmp/'src/support.py').write_text(text.replace(needle,'dt,E,0,0,1,base,source'))
    def run(args):
        subprocess.run(args,cwd=tmp,check=True)
    run(['g++','-O3','-march=native','-std=c++17','-shared','-fPIC',str(d/'src/padded.cpp'),'-o','src/pad.so'])
    run([sys.executable,'src/support.py',label,side,'--probe','--sample-every','5','--start','110','--end','180'])
    z=np.load(tmp/'data'/(label+'.npz'))
    b=np.load(d/'data'/(label+'.npz'))
    assert z['completed'] and z['probe'] and float(z['seed'])==float(b['seed'])
    assert (z['obs'][z['obs'][:,0]<=110]==b['obs'][b['obs'][:,0]<=110]).all()
    assert np.all(np.isfinite(z['obs'])) and (np.diff(z['obs'][:,25])>0).all()
    assert z['obs'][:,5].max()<1e-7
    shutil.copyfile(tmp/'data'/(label+'.npz'),here/('switch_'+side+'.npz'))
