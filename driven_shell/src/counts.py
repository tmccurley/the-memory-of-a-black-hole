"""Conditional probability of the original three-gate rule, given total n.
Sum over early counts and evaluate remaining binomial tails. Half credit for a tie.
"""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import binom
P=Path(__file__).resolve().parents[1]/'outputs'
g=pd.read_csv(P/'shell_gates.csv')
b=pd.read_csv(P/'count_experiment.csv')
rows=[]
for z in b.itertuples():
 n=z.N_total; frac=z.flat_fraction
 a=g[(g.preparation==z.preparation)&(g.shift_M==z.shift_M)&(g.history==z.history)].iloc[0]
 c=a.frozen_cut
 p=(1-frac)*a[['early','middle','late']].to_numpy(dtype=float)/a.total+frac*np.array([60,60,13])/133
 e=np.arange(n+1)
 # l/13 - e/60 - c*(m-e)/60, with m=n-e-l
 u=((1-2*c)*e+c*n)/(60/13+c)
 k=np.floor(u+1e-9)
 prob=p[2]/(p[1]+p[2])
 pickB=binom.sf(k,n-e,prob)+.5*(abs(u-k)<1e-9)*binom.pmf(k,n-e,prob)
 correct=binom.pmf(e,n,p[0])@(pickB if z.history=='B' else 1-pickB)
 rows.append(correct)
b['exact']=rows
b['diff']=b.accuracy-b.exact
assert np.all(abs(b['diff'])<6*b.MCSE+1e-4)
b.to_csv(P/'exact.csv',index=False)
print(b.query("preparation=='primary' and N_total==1000 and shift_M==0 and flat_fraction==0")[['history','accuracy','exact']])
