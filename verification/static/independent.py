"""Alternative implementations for the five mathematical and data checks. No solver imports."""
import numpy as np,pandas as pd
from pathlib import Path
from scipy.integrate import solve_ivp,quad_vec
from scipy.optimize import brentq
from scipy.interpolate import CubicSpline
from scipy.special import ndtri
from math import sqrt,pi
import sys
root=Path(sys.argv[1]); R=root/'results'
csv=lambda k:pd.read_csv(R/(k+'.csv'))
# Integrate exact monomial moments in y = u-a rather than Gaussian momentum quadrature.
def field(r,z):
 m,h=z;a=4/r;l=max(0,h-a)
 def I(c):return 10*pi*pi*r/h*sum(v*l**(i+2)/(i+1)/(i+2) for i,v in enumerate(c))
 rho=I([0,2*a**3,5*a*a,4*a,1]);p=I([0,0,4*a*a,4*a,1])/4
 return 4*pi*r*r*rho,-h*(m+4*pi*r**3*p)/r/(r-2*m)
def edge(r,z):return z[1]-4/r
edge.direction=-1;edge.terminal=True
sol=solve_ivp(field,(4,5.8),(1.,1.),events=edge,dense_output=True,rtol=1.e-12,atol=1.e-14,max_step=.0008)
outer=sol.t[-1];M,h=sol.y[:,-1];E=h*sqrt(1-2*M/outer);k=sqrt(2)*E
tc=4297000*4.92549094764e-6/M;r=9*M;mx=r/sqrt(1-2*M/r)
print('Edge, M, E, k, area fraction',outer,M,E,k,1-1/(k*M)**2)
def quad(f,a,b):
 return quad_vec(f,a,b,epsabs=2e-11,epsrel=2e-11)[0]
def paths(b,ret):
 def ext(u):
  q=sqrt(1-b*b*u*u*(1-2*M*u));return np.array([b/q,b*b/q/(1+q)])
 z=quad(ext,0,1/r)
 if ret:
  p=brentq(lambda x:x*x/(1-2/x)-(k*b)**2,3,4,xtol=1e-14)
  def inner(t):
   x=p+t*t
   return 2*sqrt(x**3/(x*x+p*x+p*p-(k*b)**2))*np.array([k*b/x**2,1/(k*(1-2/x))])
  def rest(x):
   m,hh=sol.sol(x) if x<outer else (M,E/sqrt(1-2*M/x))
   A=(E/hh)**2
   return sqrt(A/(1-2*m/x)/(1-b*b*A/x**2))*np.array([b/x**2,1/A])
  z+=2*(quad(inner,0,sqrt(4-p))+quad(rest,4,outer)+quad(rest,outer,r))
 return z
def compute(beta):
 out=[]
 for j,(lo,hi) in enumerate([(16.,mx-.0001),(8.83,9.02),(9.02,9.39)]):
  goal=beta if j==0 else 4*pi-beta
  f=lambda b:paths(b,j>0)
  b=brentq(lambda b:f(b)[0]-goal,lo,hi,xtol=2e-13)
  t=f(b)[1]*tc
  d=2e-5
  der=(f(b-2*d)-8*f(b-d)+8*f(b+d)-f(b+2*d))/(12*d)
  w=b/(mx**2*np.sin(beta)*sqrt(1-(b/mx)**2)*abs(der[0]))
  assert abs(der[1]/der[0]/b-1)<1e-7
  out.append([b,t,w])
 return np.array(out)
mid=compute(pi/2);left=compute(np.deg2rad(85));right=compute(np.deg2rad(95))
expected=csv('images').query("radius==9 and angle==90 and (order==0 or (branch=='return' and order==3))")
for j,q in enumerate(mid):
 row=[q[0],q[1]-mid[0,1],q[2]/mid[0,2]]
 print('b, delay, relative fluence',row)
 np.testing.assert_allclose(row,expected[['b','delay_s','rel']].iloc[j],rtol=1e-7,atol=1e-9)
spans=[right[0,1]-left[0,1],left[2,1]-right[1,1]]
print('Direct and joint return spans',spans)
np.testing.assert_allclose(spans,[36.730486,19.800745],atol=1e-6,rtol=0)
# Exact norms for positive sums, finite filter, and inverse check on a signed test history.
tab=csv('images').query("radius==9 and angle==90 and order>0")
k0=tab.query("branch!='return'").rel.sum();k1=tab.rel.sum()
print('Signed driver sufficient fractional correction',(k1-k0)/(1-k1))
assert (k1-k0)/(1-k1)<.012
for day,z in csv('constructed_drivers').groupby('day'):
 t=z.t_s.values
 for label in ['vacuum','shell']:
  a=z['driver_'+label].values; y=a.copy()
  for v in tab.itertuples():
   if v.branch=='return' and label=='vacuum': continue
   # First-order interpolation on uniform fitted integration grid, zero prehistory.
   tt=np.linspace(t[0],t[-1],len(t));dt=tt[1]-tt[0]
   y+=v.rel*np.interp(tt-v.delay_s,np.r_[tt[0]-dt,tt],np.r_[0,a],left=0)
  err=max(abs(y-z.S_filled.values))
  print('round-trip',day,label,err);assert err<1e-8
# Construct a masked pulse with independent numerical integrations of rate weights.
z=csv('flare_profiles');w=z[(z.day=='2024-03-21')&(z.block==0)&z.keep]
t=w.local_s.to_numpy()
x,a=np.polynomial.legendre.leggauss(12); F=np.zeros((len(t),2))
for row in csv('images').query('radius==9 and angle==90').itertuples():
 val=0
 for i in range(1,10):
  tau=t[:,None]-240-row.delay_s+1.65624*(i-5+x/2)
  val+=100*row.rel*i*(10-i)/165*(np.exp(-.5*(tau/60)**2)@a)/2
 F[:,1]+=val
 if row.branch!='return': F[:,0]+=val
np.testing.assert_allclose(F,w[['vacuum','shell']],atol=1e-9)
V=F-np.polynomial.polynomial.polyval(t,np.polynomial.polynomial.polyfit(t,F,2)).T
u=V/np.linalg.norm(V,axis=0)
q=np.diff(u,axis=1).ravel();q/=np.linalg.norm(q)
m=abs(q@F);print('March 21 block zero',len(t),m,100*ndtri(.95)/m.min())
np.testing.assert_allclose(m,csv('flare_blocks').iloc[0][['margin0','margin1']].values.astype(float),atol=1e-8)
# Compare three radii with direct paired Gaussian draws at the archived cutoffs.
modes=csv('radius_modes');rng=np.random.default_rng(77165)
rows=[]
for r in (6,9,12):
 spec=modes[(modes['sub']==3)&(modes.radius==r)]
 laws=['local_M32','local_OU']; draws={}
 for key in laws:
  l=spec[spec.law==key].eigenvalue.to_numpy()
  mat=np.column_stack([1-1/l,l-1])*.5
  draws[key]=np.vstack([rng.standard_normal((100,len(l)))**2@mat for _ in range(100)])-.5*np.log(l).sum()
 draws['separate']=sum(draws.values())
 for key,arr in draws.items():
  item=csv('radius_power').query("radius==@r and law==@key and sub==3").iloc[0]
  size,power=(arr>item.cut).mean(0)
  se=np.sqrt(item.power*(1-item.power)/len(arr))
  print(r,key,'size, power, reference, mc_se',size,power,item.power,se,flush=True)
  assert abs(power-item.power)<5*se and abs(size-.05)<.012
  rows.append(dict(radius=r,law=key,size=size,mc_power=power,reference=item.power,mc_se=se,draws=len(arr)))
pd.DataFrame(rows).to_csv(Path(__file__).with_name('gaussian_check.csv'),index=False)
