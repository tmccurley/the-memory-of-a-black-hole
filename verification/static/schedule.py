from pathlib import Path
import numpy as np,pandas as pd,sys,hashlib
D=Path(sys.argv[1]);f=D/'inputs/Stage52_Light_Curves.csv'
print(hashlib.sha256(f.read_bytes()).hexdigest())
a=pd.read_csv(f,dtype={'visit':str},low_memory=False)
g=a[a.day.str.startswith('2024')]
assert len(g)==4900 and g.S.notna().sum()==4834 and not g.duplicated(['visit','segment','integration_number']).any()
for day,d in g.groupby('day'):
    s=d.S.to_numpy()
    t=d.sw_mid_s.to_numpy()
    dt=np.median(np.diff(t))
    print(day,d.visit.iloc[0],len(d),np.isfinite(s).sum(),(np.isfinite(s[:-8]+s[4:-4]+s[8:])).sum(),dt,np.max(abs(t-np.linspace(t[0],t[-1],len(t)))))
    high=d.stage45_first_read_dn_s>30000
    print('high, A accepted, H accepted:',high.sum(),d.A[high].notna().sum(),d.H[high].notna().sum())
    assert (d.sw_start_s<d.sw_mid_s).all() and (d.sw_mid_s<d.sw_end_s).all()
    assert .99<dt/18.23916<1.01
