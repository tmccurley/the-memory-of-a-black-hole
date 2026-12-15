import numpy as np
from scipy.interpolate import CubicSpline
from scipy.special import roots_legendre
from pathlib import Path
import ctypes,sys,json
from equilibrium import Equilibrium,Gas
R=Path(__file__).resolve().parents[1]; E=.000399407895
g=Equilibrium(Gas(amplitude=10))
def bg(r):
 m,A=g.profile(r);F=1-2*m/r;B=np.sqrt(np.divide(A,F,out=np.full_like(F,g.alpha**2),where=F!=0));C=B*F
 P=np.zeros_like(r);K=P.copy();inside=(r>=g.g.R)&(r<=g.out)
 for i in np.flatnonzero(inside):
  nu=g.sol(r[i])[1];rho,pr,_=g.g.moments(r[i],nu);P[i]=4*np.pi*r[i]**2*(rho+pr)/F[i];K[i]=4*np.pi*r[i]**2*(rho-pr)
 return m,B,C,F,P,K
# Invariant distribution reduced in p/sqrt(L). N and G are number and sqrt(L)-weighted densities.
def phase(r,u):
 m,B,C,F,P,K=bg(r);q=.5*(C[:,None]*u[None,:]+B[:,None]/(r[:,None]**2*u[None,:]));span=np.maximum(0,(g.E0/q)**2-16);span[(r<g.g.R)|(r>g.out),:]=0
 z,w=roots_legendre(24);z=(z+1)/2;w=w/2
 N=np.zeros_like(q);G=N.copy();Np=N.copy();Gp=N.copy()
 for zz,ww in zip(z,w):
  L=16+span*zz**2;root=np.sqrt(L);measure=2*span*zz*ww*4*np.pi**2*10*np.sqrt(span)*zz
  f=np.maximum(0,1-q*root/g.E0)
  N+=measure*f*root;G+=measure*f*L;Np-=measure*L/g.E0;Gp-=measure*L*root/g.E0
 return N,G,Np,Gp
if __name__=='__main__':
 tag=sys.argv[1];h=float(sys.argv[2]);dt=float(sys.argv[3]);feed=float(sys.argv[4]) if len(sys.argv)>4 else 1.
 n=round(22.44/h)+1;r=np.linspace(1.56,24,n);h=r[1]-r[0];end=80;nt=round(end/dt);stride=round(.02/dt);nt=nt//stride*stride;t=np.arange(2*nt+1)*dt/2
 p=[]
 for j in 'AB':
  z=np.load(R/'inputs'/f'optical_{j}.npz');p.append(CubicSpline(z['t'],z['s']+feed*z['feed'])(t))
 p=np.ascontiguousarray(np.stack(p,axis=1));m,B,C,F,P,K=bg(r);tar=np.linspace(3.7,5.3,641);out=np.zeros((nt//stride+1,len(tar),4));ledger=np.zeros((len(out),5));ar=np.ctypeslib.ndpointer('f8',flags='C');I=ctypes.c_int;D=ctypes.c_double
 f=ctypes.CDLL(str(R/'src/wave.so')).wave;f.argtypes=[I,I,I,I,D,D,D,D]+[ar]*8;f.restype=None
 f(n,nt,stride,len(tar),r[0],h,dt,E,B,C,P,F,p,tar,out,ledger)
 np.savez_compressed(R/'data'/f'wave_{tag}.npz',r=tar,t=ledger[:,0],forcing=out,ledger=ledger,h=h,dt=dt,feed=feed)
 print(tag,'wave done',h,dt,'inner differential residual',abs(ledger[:,4]).max(),'max stress',abs(out[:,:,2:]).max(),flush=True)
