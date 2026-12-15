"""Static Einstein--Vlasov shells on the bound radial component."""
import numpy as np
from scipy.integrate import solve_ivp, cumulative_simpson
from scipy.special import beta, roots_jacobi, wrightomega
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

def tort(r,M):return r+2*M*np.log((r-2*M)/(2*M))

class Gas:
    def __init__(self,R=4,amplitude=1,k=1,ell=.5,L0=16,rest=0,n=16):
        self.R,self.amplitude,self.k,self.ell,self.L0,self.rest=R,amplitude,k,ell,L0,rest
        x,w=roots_jacobi(n,k,ell+.5)
        self.z=(x+1)/2;self.w=w/2**(k+ell+1.5)
    def moments(self,r,nu):
        """Angular beta integration, then endpoint-weighted quadrature in momentum magnitude."""
        E=np.exp(-nu);lo=np.sqrt(self.L0)/r
        if E<=np.hypot(self.rest,lo):return 0.,0.,0.
        hi=np.sqrt(E**2-self.rest**2);span=hi-lo;p=lo+span*self.z
        eps=np.hypot(p,self.rest);Z=(p-lo)*(p+lo)/p**2
        # Angular restriction |cos(theta)|<sqrt(Z); remove endpoint factors from weight.
        fac=2*np.pi*self.amplitude*span*(r*p)**(2*self.ell)*(span*(p+lo)/p**2)**(self.ell+.5)
        fac*= (span*(hi+p)/(E*(E+eps)))**self.k
        common=self.w*fac*p*p*beta(.5,self.ell+1)
        return common@eps, common@(p*p*Z/(eps*(2*self.ell+3))), common@(p*p/(2*eps)*(1-Z/(2*self.ell+3)))
class Equilibrium:
    def __init__(self,gas,rtol=2e-10,method="DOP853"):
        self.g=gas;R=gas.R;nu0=-np.log(np.hypot(gas.rest,np.sqrt(gas.L0)/R))
        def rhs(r,y):
            m,nu=y;rho,p,_=gas.moments(r,nu)
            return [4*np.pi*r*r*rho,(m+4*np.pi*r**3*p)/(r*(r-2*m))]
        def edge(r,y):return -y[1]-.5*np.log(gas.rest**2+gas.L0/r**2)
        edge.direction=-1;edge.terminal=True
        sol=solve_ivp(rhs,(R,R+100),[1.,nu0],method=method,rtol=rtol,atol=rtol*.01,
                      max_step=.10,events=edge,dense_output=True)
        if not len(sol.t_events[0]) or sol.t[-1]<R+1e-6:raise ValueError("no separated compact support")
        self.out=sol.t[-1];self.M,nuout=sol.y[:,-1];self.sol=sol.sol
        self.shift=.5*np.log1p(-2*self.M/self.out)-nuout
        self.alpha=np.exp(nu0+self.shift)/np.sqrt(1-2/R)
        self.E0=np.exp(self.shift)
        r=np.linspace(R,self.out,2401);m,nu=sol.sol(r);A=np.exp(2*(nu+self.shift))
        x=cumulative_simpson(1/np.sqrt(A*(1-2*m/r)),x=r,initial=0)
        self.xout=x[-1];self.r_of_x=PchipInterpolator(x,r);self.x_of_r=PchipInterpolator(r,x)
    def profile(self,r):
        v=np.atleast_1d(r).astype(float);mass=np.empty_like(v);A=mass.copy()
        a=v<self.g.R;b=v>self.out;c=~(a|b)
        mass[a]=1;A[a]=self.alpha**2*(1-2/v[a]);mass[b]=self.M;A[b]=1-2*self.M/v[b]
        if np.any(c):
            mass[c],nu=self.sol(v[c]);A[c]=np.exp(2*(nu+self.shift))
        return mass,A
    def radius(self,x):
        x=np.asarray(x);r=np.empty_like(x,dtype=float);a=x<0;b=x>self.xout;c=~(a|b)
        for mask,M,offset,R,rate in [(a,1,0,self.g.R,self.alpha),(b,self.M,self.xout,self.out,1)]:
            z=(tort(R,M)+(x[mask]-offset)*rate)/(2*M)-1
            r[mask]=2*M*(1+wrightomega(z))
        r[c]=self.r_of_x(x[c]);return r
    def U(self,x):
        r=self.radius(x);return self.profile(r)[1]/r**2
    def extrema(self):
        r=np.linspace(self.g.R,self.out,151)
        def sign(r):
            m,nu=self.sol(r);_,p,_=self.g.moments(r,nu)
            return 3*m+4*np.pi*r**3*p-r
        g=[sign(z) for z in r]
        zeros=[brentq(sign,a,b) for a,b,u,v in zip(r,r[1:],g,g[1:]) if u*v<0]
        return [3.,*zeros,3*self.M] if self.out<3*self.M else [3.,*zeros]
