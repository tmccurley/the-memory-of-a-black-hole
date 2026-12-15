from prepare import phase,R,np
from numpy.polynomial.legendre import leggauss
for j in (1,2,3):
 h=.03/j;du=.012/j;i0=58*j
 r=1.56+(i0+np.arange(87*j)+.5)*h
 u=.14+(np.arange(60*j)+.5)*du
 base=np.zeros((2,len(r),len(u)))
 z,w=leggauss(3)
 for y,a in zip(z,w):
  for v,b in zip(z,w):
   N,G,*_=phase(r+y*h/2,u+v*du/2)
   base+=np.stack([G,N])*a*b/4
 np.savez(R/'inputs'/f'L{j}.npz',base=base,r=r,u=u,h=h,du=du,i0=i0,nw=748*j,r0=1.56,dt=1./(100*j),seed=-.00018760127683445322)
s=(R/'src/run.py').read_text()
s=s.replace("('centerA.npz' if a.grid=='coarse' else 'finecenterA.npz')","(a.tag[:2]+'.npz')")
(R/'src/run_levels.py').write_text(s)
