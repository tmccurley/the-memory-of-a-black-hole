#include <vector>
#include <cmath>
#include <algorithm>
#include <cstdio>
#include <cstring>
using V=std::vector<double>;
// Independent nonlinear Eulerian finite-volume transport, with optional equilibrium flux subtraction.
// State: G,N on material cells, q on whole radial faces, outer tube mass.
extern "C" int march(int nw,int i0,int nr,int nu,int nt,int stride,double r0,double h,double u0,double du,double dt,double E,int balanced,int closed,int positive,const double* base_in,const double* port,const double* start,double* final,double* obs,double* initial,int ne,int closure,int live,int probe,const double* probeport){
 const int n=nr*nu,nq=nw+1,iz=2*n+nq,ie=iz+1,iU=ie+ne,iW=iU+1,iRad=iW+1,ip=iRad+1,ipe=ip+nq,sz=ipe+ne,rs=(nr+1)*nu,us=nr*(nu+1); const double vol=h*du,he=1./(ne-1),R=r0+nw*h;
 V base_store(base_in,base_in+2*n),y(start,start+sz),a(sz),b(sz),c(sz),d(sz),tmp(sz),ref(sz),P(nw),K(nw),m(nq),B(nq),C(nq),D(nq),expP(nw),phiP(nw),gravP(nw),gravK(nw),pm(nw),km(nw),pot(nq),integ(nq),gr(nq),rf(2*rs),uf(2*us),rf0(2*rs),uf0(2*us),vf(rs),vu(us),rad(nq),invrr(nq),uc(nu),ui(nu+1),iu(nu),iup(nu),qzero(nq,0.),fluxR(nq),physical(nq),drain(n),gw(nq),gface(nu);
 V em(ne),eb(ne),ec(ne),ep(ne-1),ek(ne-1),ex(ne),eg(ne),ePot(ne),wPot(nq),wePot(ne);
 double ret=0,bondim=0,news=0,prnews=0,clockrate=1,workrate=0,passwork=0,portmass=0,tubeflux=0,jump=0,innerflux=0;
 const double* base=base_store.data();
 // Positive endpoint moment representation: G=4*lo+6*hi, N=lo+hi.
 auto transform=[&](double* z){for(int i=0;i<n;i++){double G=z[i],N=z[n+i];z[i]=(6*N-G)/2;z[n+i]=(G-4*N)/2;}};
 auto untransform=[&](double* z){for(int i=0;i<n;i++){double lo=z[i],hi=z[n+i];z[i]=4*lo+6*hi;z[n+i]=lo+hi;}};
 auto GG=[&](const double* z,int i){return positive?4*z[i]+6*z[n+i]:z[i];};
 auto NN=[&](const double* z,int i){return positive?z[i]+z[n+i]:z[n+i];};
 if(positive){transform(base_store.data());transform(y.data());}
 for(int i=0;i<nq;i++){rad[i]=r0+i*h;invrr[i]=1/(rad[i]*rad[i]);}
 for(int j=0;j<nu;j++){uc[j]=u0+(j+.5)*du;iu[j]=1/uc[j];iup[j]=1/((u0+j*du)*(u0+(j+1)*du));}for(int j=0;j<=nu;j++)ui[j]=u0+j*du;
 const int gate0=std::lround((2.65-r0)/h),gate1=std::lround((4.47-r0)/h);double rmean=0,ntot=0,gtot=0;
 double gsum=0;for(int i=0;i<nq;i++){double z=(rad[i]-4.47)/.18;gw[i]=std::abs(z)<4?std::exp(-.5*z*z):0.;gsum+=gw[i];}for(double& w:gw)w/=gsum;
 double weakMass=0,highFlux=0;
 auto loads=[&](const double* f,const double* q){std::fill(pm.begin(),pm.end(),0);std::fill(km.begin(),km.end(),0);for(int i=0;i<nr;i++){double p=0,k=0,r=rad[i+i0]+.5*h;for(int j=0;j<nu;j++){double g=GG(f,i*nu+j);p+=g*uc[j];k+=g*iu[j];}pm[i+i0]=p*du;km[i+i0]=k*du/(r*r);}for(int i=0;i<nw;i++){double r=rad[i]+.5*h,z=(q[i+1]-q[i])/h;P[i]=pm[i]+E*z*z;K[i]=km[i]+E*600*.5*(q[i]*q[i]+q[i+1]*q[i+1])/(r*r);double v=h*P[i]/r;expP[i]=std::exp(-v);phiP[i]=std::abs(v)<1e-8?1-v*.5+v*v/6:-std::expm1(-v)/v;}};
 auto constraint=[&](const double* f,const double* q,double outer){loads(f,q);B[nw]=1;for(int i=nw-1;i>=0;i--)B[i]=B[i+1]*expP[i];
 if(closure==0){m[nw]=outer;for(int i=nw-1;i>=0;i--)m[i]=(m[i+1]-.5*h*(P[i]+K[i])*phiP[i])/expP[i];}
 else{m[0]=outer;for(int i=0;i<nw;i++)m[i+1]=m[i]*expP[i]+.5*h*(P[i]+K[i])*phiP[i];}for(int i=0;i<nq;i++){C[i]=B[i]*(1-2*m[i]/rad[i]);D[i]=B[i]*invrr[i];}};
 auto initial_mass=[&](const double* f){loads(f,qzero.data());double M=1;for(int i=0;i<nw;i++)M=M*expP[i]+.5*h*(P[i]+K[i])*phiP[i];return M;};
 std::copy_n(base,2*n,ref.data());ref[iz]=closure?1.:initial_mass(base);initial[0]=initial_mass(base);
 for(int i=0;i<nr;i++)for(int j=0;j<nu;j++){int l=i*nu+j;ntot+=NN(base,l)*vol;gtot+=GG(base,l)*vol;rmean+=NN(base,l)*vol*(rad[i0+i]+h*.5);}rmean/=ntot;initial[1]=ntot;initial[2]=gtot;initial[3]=rmean;
 if(y[iz]==0)y[iz]=closure?1.:initial_mass(y.data());initial[4]=initial_mass(y.data());
 auto face_vel=[&](){for(int i=0;i<=nr;i++){double cc=.5*C[i+i0],dd=.5*D[i+i0];for(int j=0;j<nu;j++)vf[i*nu+j]=cc-dd*iup[j];}for(int i=0;i<nr;i++){double cc=-.5*(C[i+i0+1]-C[i+i0])/h,dd=-.5*(D[i+i0+1]-D[i+i0])/h;for(int j=0;j<=nu;j++)vu[i*(nu+1)+j]=cc*ui[j]+dd/ui[j];}};
 // Padded stencils outside the grid are zero. Fifth-order upwind linear reconstruction.
 auto transport_flux=[&](const double* f){face_vel();for(int l=0;l<2;l++){const double* z=f+l*n;double* fr=rf.data()+l*rs,*fu=uf.data()+l*us;
 for(int i=0;i<=nr;i++){for(int j=0;j<nu;j++){double v=vf[i*nu+j];auto get=[&](int ii){return ii<0||ii>=nr?0.:z[ii*nu+j];};double ff;if(i>=3&&i<=nr-3){const double* s=z+i*nu+j;ff=v>=0?(2*s[-3*nu]-13*s[-2*nu]+47*s[-nu]+27*s[0]-3*s[nu])/60:(2*s[2*nu]-13*s[nu]+47*s[0]+27*s[-nu]-3*s[-2*nu])/60;}else ff=v>=0?(2*get(i-3)-13*get(i-2)+47*get(i-1)+27*get(i)-3*get(i+1))/60:(2*get(i+2)-13*get(i+1)+47*get(i)+27*get(i-1)-3*get(i-2))/60;fr[i*nu+j]=((closed&&(i==0||i==nr))||(i==0&&v>0)||(i==nr&&v<0))?0:v*ff;}}
 for(int i=0;i<nr;i++){const double* s=z+i*nu;for(int j=0;j<=nu;j++){double v=vu[i*(nu+1)+j];auto get=[&](int jj){return jj<0||jj>=nu?0.:s[jj];};double ff;if(j>=3&&j<=nu-3)ff=v>=0?(2*s[j-3]-13*s[j-2]+47*s[j-1]+27*s[j]-3*s[j+1])/60:(2*s[j+2]-13*s[j+1]+47*s[j]+27*s[j-1]-3*s[j-2])/60;else ff=v>=0?(2*get(j-3)-13*get(j-2)+47*get(j-1)+27*get(j)-3*get(j+1))/60:(2*get(j+2)-13*get(j+1)+47*get(j)+27*get(j-1)-3*get(j-2))/60;fu[i*(nu+1)+j]=((closed&&(j==0||j==nu))||(j==0&&v>0)||(j==nu&&v<0))?0:v*ff;}}
 }};
 constraint(base,qzero.data(),ref[iz]);transport_flux(base);rf0=rf;uf0=uf;
 double res=0,resn=0,mag=0,maxres=0;for(int i=0;i<nr;i++)for(int j=0;j<nu;j++){double v=-(rf0[(i+1)*nu+j]-rf0[i*nu+j])/h-(uf0[i*(nu+1)+j+1]-uf0[i*(nu+1)+j])/du;res+=std::abs(v)*vol;mag+=std::abs(base[i*nu+j])*vol;maxres=std::max(maxres,std::abs(v));resn+=std::abs(-(rf0[rs+(i+1)*nu+j]-rf0[rs+i*nu+j])/h-(uf0[us+i*(nu+1)+j+1]-uf0[us+i*(nu+1)+j])/du)*vol;}initial[5]=res/mag;initial[6]=resn/ntot;initial[7]=maxres;initial[8]=m[0];initial[9]=gate1*h+r0;
 // Subtraction is the difference of two conservative fluxes; no forcing-dependent correction or clipping.
 if(!balanced){std::fill(rf0.begin(),rf0.end(),0);std::fill(uf0.begin(),uf0.end(),0);}
 auto gradient=[&](const double* q,int i){if(i==0)return (-3*q[0]+4*q[1]-q[2])/(2*h);if(i==nw)return (3*q[nw]-4*q[nw-1]+q[nw-2])/(2*h);if(i==1||i==nw-1)return (q[i+1]-q[i-1])/(2*h);return (q[i-2]-8*q[i-1]+8*q[i+1]-q[i+2])/(12*h);};
 auto extgrad=[&](const double* q,int i){if(i==0)return (-11*q[0]+18*q[1]-9*q[2]+2*q[3])/(6*he);if(i==ne-1)return (11*q[i]-18*q[i-1]+9*q[i-2]-2*q[i-3])/(6*he);if(i==1||i==ne-2)return (q[i+1]-q[i-1])/(2*he);return (q[i-2]-8*q[i-1]+8*q[i+1]-q[i+2])/(12*he);};
 auto intup=[&](const double* q,int i){if(C[i]>=0&&i>=2&&i+1<nq)return (q[i-2]-6*q[i-1]+3*q[i]+2*q[i+1])/(6*h);if(C[i]<0&&i>=1&&i+2<nq)return (-q[i+2]+6*q[i+1]-3*q[i]-2*q[i-1])/(6*h);if(i==nw)return (11*q[nw]-18*q[nw-1]+9*q[nw-2]-2*q[nw-3])/(6*h);return gradient(q,i);};
 auto extup=[&](const double* q,int i){if(i>=1&&i+2<ne)return (-q[i+2]+6*q[i+1]-3*q[i]-2*q[i-1])/(6*he);return extgrad(q,i);};
 auto exterior=[&](const double* q){em[0]=m[nw];eb[ne-1]=1.;for(int i=0;i<ne-1;i++){double x=(1-(i+.5)*he)/R,g=(q[i+1]-q[i])/he;ep[i]=E*he*(1-(i+.5)*he)*(1-(i+.5)*he)*g*g/R;ek[i]=E*he*600*.5*(q[i]*q[i]+q[i+1]*q[i+1])/R;double a=x*ep[i],e=std::exp(-a),phi=std::abs(a)<1e-8?1-a/2+a*a/6:-std::expm1(-a)/a;em[i+1]=e*em[i]+.5*(ep[i]+ek[i])*phi;}
 for(int i=ne-2;i>=0;i--){double x=(1-(i+.5)*he)/R;eb[i]=eb[i+1]*std::exp(-x*ep[i]);}for(int i=0;i<ne;i++){double x=(1-i*he);ec[i]=eb[i]*(1-2*em[i]*x/R)*x*x/R;}clockrate=1/eb[0];bondim=em.back();};
 auto exwave=[&](const double* q,double* out,double outgoing){double integ=0;for(int i=0;i<ne;i++)ePot[i]=600*eb[i]*q[i]/R;for(int i=0;i<ne;i++){if(i){double val=.5*(ePot[i-1]+ePot[i]);if(i>=2&&i+1<ne)val=(26*val-ePot[i-2]-ePot[i+1])/24;integ+=he*val;}out[i]=outgoing+.5*clockrate*(ec[i]*extup(q,i)-integ);}};
 auto inwave=[&](const double* q,double* out,double in){for(int i=0;i<nq;i++)pot[i]=600*B[i]*q[i]*invrr[i];integ[nw]=0;for(int i=nw-1;i>=0;i--)integ[i]=integ[i+1]+h*(i>0&&i<nw-1?(-pot[i-1]+13*pot[i]+13*pot[i+1]-pot[i+2])/24:(pot[i]+pot[i+1])/2);for(int i=0;i<nq;i++)out[i]=in-.5*(integ[i]+C[i]*intup(q,i));};
 auto rhs=[&](const V& z,V& dz,double source,double ps,double* di){const double* f=z.data(),*q=f+2*n,*qe=z.data()+ie;constraint(f,q,z[iz]);portmass=m[nw];exterior(qe);ret=live?.5*clockrate*ec[0]*extgrad(qe,0):0.;double in=source+ret;transport_flux(f);di[4]=di[5]=0.;
 for(int i=0;i<2*rs;i++)rf[i]-=rf0[i];for(int i=0;i<2*us;i++)uf[i]-=uf0[i];
 if(positive)for(int l=0;l<2;l++){double* fr=rf.data()+l*rs,*fu=uf.data()+l*us;const double* z=f+l*n;
 for(int i=0;i<nr;i++)for(int j=0;j<nu;j++){int l0=i*nu+j,jj=i*(nu+1)+j;double rate=(std::max(fr[l0+nu],0.)+std::max(-fr[l0],0.))/h+(std::max(fu[jj+1],0.)+std::max(-fu[jj],0.))/du;double rem=dt*rate;drain[l0]=(rem>0&&rem>z[l0])?std::max(0.,(1-1e-13)*z[l0]/rem):1.;}
 for(int i=0;i<=nr;i++)for(int j=0;j<nu;j++){int l0=i*nu+j;double v=fr[l0],s=1.;if(v>0&&i>0)s=drain[l0-nu];if(v<0&&i<nr)s=drain[l0];di[4]+=std::abs(v)*(1-s)*du;di[5]+=std::abs(v)*du;fr[l0]*=s;}
 for(int i=0;i<nr;i++)for(int j=0;j<=nu;j++){int l0=i*(nu+1)+j;double v=fu[l0],s=1.;if(v>0&&j>0)s=drain[i*nu+j-1];if(v<0&&j<nu)s=drain[i*nu+j];di[4]+=std::abs(v)*(1-s)*h;di[5]+=std::abs(v)*h;fu[l0]*=s;}}
 for(int l=0;l<2;l++)for(int i=0;i<nr;i++)for(int j=0;j<nu;j++){int rr=l*rs+i*nu+j,uu=l*us+i*(nu+1)+j;dz[l*n+i*nu+j]=-(rf[rr+nu]-rf[rr])/h-(uf[uu+1]-uf[uu])/du;}

 di[4]=di[5]=0;
 for(int l=0;l<2;l++){
   for(int j=0;j<nu;j++){di[4]-=du*rf[l*rs+j];di[5]+=du*rf[l*rs+nr*nu+j];}
   for(int i=0;i<nr;i++)di[5]+=h*(uf[l*us+i*(nu+1)+nu]-uf[l*us+i*(nu+1)]);
 }
 inwave(q,dz.data()+2*n,in);double outgoing=-.5*C[nw]*intup(q,nw);exwave(qe,dz.data()+ie,outgoing);news=dz[ie+ne-1]/clockrate;
 tubeflux=E*(in*in-outgoing*outgoing);double qv0=dz[2*n];innerflux=E*qv0*(qv0+C[0]*gradient(q,0))/B[0];dz[iz]=closure?innerflux:tubeflux;
 // No material in the inner vacuum cut: inner closure stops being physically valid if this fails.
 dz[iU]=clockrate;workrate=E*(source*source+2*source*ret);dz[iW]=workrate;dz[iRad]=E*news*news*clockrate;jump=q[nw]-qe[0];
 if(probe){const double* p=z.data()+ip,*pe=z.data()+ipe;double retp=.5*clockrate*ec[0]*extgrad(pe,0),outp=-.5*C[nw]*intup(p,nw);inwave(p,dz.data()+ip,ps+retp);exwave(pe,dz.data()+ipe,outp);prnews=dz[ipe+ne-1]/clockrate;passwork=ps*ps+2*ps*retp;}else{std::fill(dz.begin()+ip,dz.end(),0.);prnews=0;passwork=0;}
 // Physical flux of deposited distribution through a face, using centered face density, not the well-balanced numerical flux.
 for(int l=0;l<2;l++){int g=l==0?gate0:gate1,ii=g-i0;double fr=0,F=1-2*m[g]/rad[g];if(ii>0&&ii<nr){for(int j=0;j<nu;j++){double v= .5*(C[g]-D[g]*iu[j]*iu[j]);double fg=.5*(GG(f,ii*nu+j)+GG(f,(ii-1)*nu+j));fr-=.5*(F*uc[j]+invrr[g]*iu[j])*v*fg*du;}}
 double qv=dz[2*n+g];di[l]=fr+E*qv*(qv+C[g]*gradient(q,g))/B[g];}
 di[2]=E*in*in;di[3]=E*outgoing*outgoing;di[9]=passwork;di[10]=source;di[11]=innerflux;
 // Independent high-order reconstruction of physical flux. No change to the evolution.
 di[6]=di[7]=di[8]=0.;weakMass=0.;highFlux=0.;
 for(int g=0;g<nq;g++)if(gw[g]>0||g==gate1){int ii=g-i0;double F=1-2*m[g]/rad[g],low=0,hi=0;
 if(ii>1&&ii<nr-1){for(int j=0;j<nu;j++){double z0=GG(f,(ii-2)*nu+j),z1=GG(f,(ii-1)*nu+j),z2=GG(f,ii*nu+j),z3=GG(f,(ii+1)*nu+j);gface[j]=(-z0+7*z1+7*z2-z3)/12;double v=.5*(C[g]-D[g]*iu[j]*iu[j]);low-=.25*(F*uc[j]+invrr[g]*iu[j])*v*(z1+z2)*du;}
 for(int j=0;j<nu;j++){double gc=gface[j],gm=j?gface[j-1]:0.,gp=j+1<nu?gface[j+1]:0.,sl=(gp-gm)/2,cu=(gp-2*gc+gm)/2;for(double x:{-.3872983346207417,0.,.3872983346207417}){double w=x==0?4./9:5./18,u=uc[j]+du*x,v=.5*(C[g]-D[g]/(u*u)),gv=gc+sl*x+cu*(x*x-1./12);hi-=w*.5*(F*u+invrr[g]/u)*v*gv*du;}}}
 double qv=dz[2*n+g],ef=E*qv*(qv+C[g]*gradient(q,g))/B[g];if(g==gate1){di[6]=hi+ef;highFlux=hi+ef;}di[7]+=gw[g]*(low+ef);di[8]+=gw[g]*(hi+ef);weakMass+=gw[g]*m[g];}

 };
 double accum[12]={},di[12],d1[12],d2[12],d3[12],d4[12],minG=0,minN=0;
 for(int t=0;t<=nt;t++){
 if(t%stride==0){rhs(y,a,port[2*t],probeport[2*t],di);double* o=obs+size_t(t/stride)*40;double N=0,G=0,negG=0,negN=0,rb=0,bdG=0,bdN=0,em=0,maxf=0,edgemax=0;for(int i=0;i<nr;i++)for(int j=0;j<nu;j++){int l=i*nu+j;double gg=GG(y.data(),l),nn=NN(y.data(),l);G+=gg*vol;N+=nn*vol;rb+=nn*vol*(rad[i0+i]+.5*h);negG+=std::max(0.,-gg)*vol;negN+=std::max(0.,-nn)*vol;if(i<3||i>=nr-3||j<3||j>=nu-3){bdG+=std::abs(gg)*vol;bdN+=std::abs(nn)*vol;}maxf=std::max(maxf,std::abs(gg));}
 for(int i=0;i<nw;i++)em+=.5*h*(std::abs(P[i]-pm[i])+std::abs(K[i]-km[i]));o[0]=t*dt;o[1]=rb/N-rmean;o[2]=N;o[3]=G;o[4]=negN/ntot;o[5]=negG/gtot;o[6]=bdN/ntot;o[7]=bdG/gtot;o[8]=portmass;o[9]=m[gate0];o[10]=m[gate1];o[11]=accum[0];o[12]=accum[1];o[13]=accum[2];o[14]=accum[3];o[15]=m[0];o[16]=em;o[17]=maxf;o[18]=accum[4];o[19]=accum[5];o[20]=accum[6];o[21]=accum[7];o[22]=accum[8];o[23]=weakMass;o[24]=highFlux;o[25]=y[iU];o[26]=bondim;o[27]=news;o[28]=y[iW];o[29]=y[iRad];o[30]=ret;o[31]=prnews;o[32]=accum[9];o[33]=jump;o[34]=accum[10];o[35]=clockrate;o[36]=tubeflux;o[37]=innerflux;o[38]=y[iz];o[39]=accum[11];
 if(!std::isfinite(o[1])||o[5]>.3||std::abs(y[iz])>10){std::copy(y.begin(),y.end(),final);if(positive)untransform(final);return t;}}
 if(t==nt)break;
 if(positive){ // SSPRK3: each Euler stage obeys the outflow positivity bound.
 rhs(y,a,port[2*t],probeport[2*t],d1);for(int i=0;i<sz;i++)tmp[i]=y[i]+dt*a[i];rhs(tmp,b,port[2*t+2],probeport[2*t+2],d2);for(int i=0;i<sz;i++)tmp[i]=.75*y[i]+.25*(tmp[i]+dt*b[i]);rhs(tmp,c,port[2*t+1],probeport[2*t+1],d3);for(int i=0;i<sz;i++)y[i]=y[i]/3+2*(tmp[i]+dt*c[i])/3;for(int i=0;i<12;i++)accum[i]+=dt*(d1[i]+d2[i]+4*d3[i])/6;
 }else{rhs(y,a,port[2*t],probeport[2*t],d1);for(int i=0;i<sz;i++)tmp[i]=y[i]+dt*.5*a[i];rhs(tmp,b,port[2*t+1],probeport[2*t+1],d2);for(int i=0;i<sz;i++)tmp[i]=y[i]+dt*.5*b[i];rhs(tmp,c,port[2*t+1],probeport[2*t+1],d3);for(int i=0;i<sz;i++)tmp[i]=y[i]+dt*c[i];rhs(tmp,d,port[2*t+2],probeport[2*t+2],d4);for(int i=0;i<sz;i++)y[i]+=dt*(a[i]+2*b[i]+2*c[i]+d[i])/6;for(int i=0;i<12;i++)accum[i]+=dt*(d1[i]+2*d2[i]+2*d3[i]+d4[i])/6;}
 }
 std::copy(y.begin(),y.end(),final);if(positive)untransform(final);return nt;
}
