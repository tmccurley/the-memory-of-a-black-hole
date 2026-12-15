"""Selected manuscript checks, from the unpacked collection. No network."""
from pathlib import Path
import hashlib
import numpy as np, pandas as pd
P=Path(__file__).resolve().parents[1]
D=P/'driven_shell';Q=P/'jwst_nircam_sgrA'
assert hashlib.sha256((Q/'inputs/Stage52_Light_Curves.csv').read_bytes()).hexdigest()=='e07a14d2803270e95f036e08529807b2bf4857c3607349a1a423404da73b62d5'
def close(x,y,a=5.e-6):
    np.testing.assert_allclose(x,y,atol=a,rtol=0)
def read(s):
    return pd.read_csv(D/'results'/(s+'.csv'))
def phot(s):
    return pd.read_csv(Q/'outputs'/(s+'.csv'))
q=phot('by_date').query("state=='low' and test=='SH'").sort_values('day')
close(q.n,[19,28,25]);close(q.correct,[18,24,20]);close(q.ids.sum(),2394)
r=phot('paired_blocks').query("state=='low' and test=='SH'").iloc[0]
close([r.equal_date,r.low,r.high],[.86817043,.79074074,.93667711])
k=phot('order_recheck').query("key=='H' and p>=.95")
assert len(k)==54 and k.win.sum()==48
close(sum(1-k.p),.2202137)
print('Matched photometry, vote counts, confidence calculation and error diagnostic checked.')
f=read('gaps').query('T==75').sort_values('grid')
close(f.gap,[2.67532137,2.71970779,2.72455969])
close(f.gap_quad,[2.67218892,2.71799156,2.72409224])
close(f.B-f.A,f.gap,1e-10)
b=read('residuals').query("tag in ['L1','L2','L3'] and kind=='shell' and v==75").sort_values('tag')
close(b.maxdiff,[4.434317e-5,1.857399e-5,5.418964e-6],1e-10)
d=read('powers').query("lo==165").set_index('tag')
close(d.loc[['particle','sc','sf'],'ratio'],[2.345229,2.037063,2.180727])
close(d.loc['sf',['discrep','cos']].astype(float),[.082712,.999908])
s=read('support').dropna(subset=['count_err'])
assert np.max(abs(s.count_err))<1e-9
q=read('transfer')
assert (q.history==q.decision).all()
close(q.query("tag=='sf'").other178.to_numpy(),[.05914631,.00000262])
z=read('project')
assert set(z.query('marginA<0').tag)=={'nc','sc','wc'} and sum(z.marginA<0)==6 and min(z.marginB)>0
close(z.query("tag=='sf'").fixed95,[808.0261,1659.7824,2098.0356],.001)
p=pd.read_csv(D/'outputs'/'exact.csv')
close(p['exact'].iloc[:2],[.9516078,.86646964])
print('Matched grids, signed probe differences, number ledger, transferred classifiers and counter checked.')
print('Internal arithmetic checks only. No continuum or calibration certification.')
