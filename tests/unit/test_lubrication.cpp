// Gap between spheroids, squeeze lubrication and rotational crowding (lubricationMath.H)
#include <cstdio>
#include <random>
#include <vector>
#include "lubricationMath.H"
using namespace sqLub;
static int fails=0,n_=0;
#define CHECK(c,...) do{n_++; if(!(c)){fails++; printf("  FAIL: " __VA_ARGS__); printf("\n");}}while(0)
int main(){
  std::mt19937 g(7); std::normal_distribution<double> N(0,1); std::uniform_real_distribution<double> U(0,1);
  auto dir=[&](){ V v{N(g),N(g),N(g)}; return (1/norm(v))*v; };
  // 1. equal and unequal spheres: gap and F = 6 pi mu Rred^2 U/h
  double w=0; for(int i=0;i<200;i++){ double R1=.2+U(g),R2=.2+U(g),h=1e-3+.1*U(g); V n=dir();
    Spheroid a{{0,0,0},dir(),R1,R1}, b{(R1+R2+h)*n,dir(),R2,R2}; Gap r=gap(a,b); double Rr=R1*R2/(R1+R2);
    w=std::max(w,std::max(std::fabs(r.g/h-1),std::fabs(squeezeCoeff(r)/(6*M_PI*Rr*Rr)-1))); }
  printf("  spheres: gap and 6 pi mu Rr^2/h, worst %.1e\n",w); CHECK(w<1e-9,"spheres %.2e",w);
  // 2. random spheroid pairs: gap against brute-force minimum distance; p2-p1 along n
  double wg=0,wp=0; int bad=0,used=0; for(int i=0;i<300;i++){ double c=.2371*(1+4*U(g)); Spheroid a{{0,0,0},dir(),.2371,c}, b{(2.05*c)*dir(),dir(),.2371,c};
    if(i%2) { b.x=(.55*c+.25*U(g))*dir()+b.x; }
    { Gap q=gap(a,b); V n=q.n; b.x=b.x-(q.g-(.002+.2*U(g)))*n; }       // move to a small gap
    Gap r=gap(a,b); if(!r.ok) bad++; if(r.g<=0) continue; used++;
    // brute force: alternating projection refined from many starts on the surfaces
    double best=1e9; for(int s=0;s<40;s++){ V m=dir(); double step=.3, gm=-1e9; auto G=[&](V q){return dot(q,b.x-a.x)-a.h(q)-b.h(q);};
      for(int k=0;k<4000&&step>1e-9;k++){ V q=m+step*V{N(g),N(g),N(g)}; q=(1/norm(q))*q; double v=G(q); if(v>gm){gm=v;m=q;} else step*=.985; }
      best=(s==0)?gm:std::max(best,gm); }
    wg=std::max(wg,std::fabs(best-r.g)); wp=std::max(wp,norm((r.p2-r.p1)-r.g*r.n)); }
  printf("  %d spheroid pairs: gap vs a random search of the separating planes %.1e, closest points along the normal %.1e, not converged %d\n",used,wg,wp,bad);
  CHECK(wg<1e-7&&wp<1e-8&&bad==0&&used>200,"spheroid gap");
  // 3. force coefficient against a numerical solution-free integral of p over the true curvatures:
  //    curvatures from finite differences of the actual surface separation along the normal
  double wk=0; for(int i=0;i<60;i++){ Spheroid a{{0,0,0},dir(),.2371,.7114}, b{1.6*dir(),dir(),.2371,.7114}; Gap r=gap(a,b); b.x=b.x-(r.g-.01)*r.n; r=gap(a,b);
    V t=std::fabs(r.n.x)<.6?V{1,0,0}:V{0,1,0}; V e=t-dot(t,r.n)*r.n; e=(1/norm(e))*e; V f=cross(r.n,e);
    auto surf=[&](const Spheroid&s,V o,V d){ // distance from o along d to the surface of s (nearest root)
      double A=1/(s.a*s.a),C=1/(s.c*s.c); V u=o-s.x; double du=dot(d,s.k),uu=dot(u,s.k); double aa=A+(C-A)*du*du, bb=A*dot(d,u)+(C-A)*du*uu, cc=A*dot(u,u)+(C-A)*uu*uu-1; return cc/(-bb+std::sqrt(bb*bb-aa*cc)); };
    V o=.5*(r.p1+r.p2); double q=1e-3; auto H=[&](double s,double t2){ V p=o+s*e+t2*f; return surf(b,p,r.n)+surf(a,p,-1.0*r.n); };
    double kee=(H(q,0)+H(-q,0)-2*H(0,0))/(q*q),kff=(H(0,q)+H(0,-q)-2*H(0,0))/(q*q),kef=(H(q,q)-H(q,-q)-H(-q,q)+H(-q,-q))/(4*q*q);
    wk=std::max(wk,std::max(std::fabs((kee+kff)/r.ksum-1),std::fabs((kee*kff-kef*kef)/r.k1k2-1))); }
  printf("  film curvatures vs the actual surfaces, worst %.1e\n",wk); CHECK(wk<2e-3,"curvatures %.2e",wk);
  // 4. pressure solves Reynolds' equation: div(H^3 grad p) = -12 mu U, and its integral is F
  { double k1=1.7,k2=6.1,h=.03,p0=6/(k1+k2); auto Hf=[&](double x,double y){return h+.5*(k1*x*x+k2*y*y);}; auto p=[&](double x,double y){double q=Hf(x,y);return p0/(q*q);};
    double wr=0,d=1e-4; for(int i=0;i<50;i++){ double x=.2*(U(g)-.5),y=.2*(U(g)-.5); auto fx=[&](double X){return std::pow(Hf(X,y),3)*(p(X+d,y)-p(X-d,y))/(2*d);}; auto fy=[&](double Y){return std::pow(Hf(x,Y),3)*(p(x,Y+d)-p(x,Y-d))/(2*d);};
      wr=std::max(wr,std::fabs(((fx(x+d)-fx(x-d))+(fy(y+d)-fy(y-d)))/(2*d)/12+1)); }
    double F=0; int M=2000; double S=40; for(int i=0;i<M;i++) for(int j=0;j<M;j++){ double a=(i+.5)/M*2-1,b=(j+.5)/M*2-1; double x=S*a*a*a*a*a,y=S*b*b*b*b*b; F+=p(x,y)*S*5*std::pow(a,4)*S*5*std::pow(b,4)*4./M/M; }
    double Fx=12*M_PI/((k1+k2)*std::sqrt(k1*k2)*h); printf("  Reynolds equation residual %.1e, integral of p / F = %.5f\n",wr,F/Fx); CHECK(wr<1e-4&&std::fabs(F/Fx-1)<3e-3,"Reynolds"); }
  // 5. head-on spheres with the force updated only every dt, as in the solver: speed at contact vs exact,
  //    U = U0 - C/m [ln(ho/hm) - (ho-hm)/ho + 1 - hm/ho], for thin and very thin saturation gaps
  { double R=.342,d=2*R,m=4./3*M_PI*R*R*R/2,ho=.1*d,dt=4.07e-3,v0=.06; for(double tau: {50.,133.,400.}) for(double hm: {.01*d,1e-3*d,1e-4*d}){
      double mu=d*d/(18*tau),C=1.5*M_PI*mu*R*R,h=ho,v=v0; while(h>0&&v>1e-9){ double F=filmForce(h,v,C,m,hm,ho,dt); double a=F/m; double tt=dt; double hn=h-v*dt+.5*a*dt*dt;
        if(hn<=0){ double q=v*v-2*a*h; tt=a>0?(v-std::sqrt(std::max(0.,q)))/a:h/v; v-=a*tt; break; } h=hn; v-=a*dt; }
      double ex=std::max(0.,v0-C/m*std::log(ho/hm)); printf("  head-on, tau %4.0f, minGap/d %.0e: speed at contact %.5f, exact %.5f\n",tau,hm/d,v,ex); CHECK(std::fabs(v-ex)<.02*v0,"head-on"); } }
  // 6. limits of the interval force
  CHECK(std::fabs(filmForce(.02,.05,3.,2.,1e-3,.07,1e-7)/(3.*(1/.02-1/.07)*.05)-1)<1e-4,"filmForce for small dt");
  CHECK(filmForce(1e-4,.05,1e6,1.,1e-3,.07,.004)<=.05/.004*(1+1e-12),"film cannot reverse the motion");
  CHECK(filmForce(.01,-.05,3.,2.,1e-3,.07,1e-7)<0,"film resists separation");
  CHECK(brinkmanRotation(0)==1&&std::fabs(brinkmanRotation(1e6)/(1e6/3)-1)<1e-5,"Brinkman limits");
  // Brinkman factor against the numerical derivative of the exact velocity field v = (1+s r) exp(-s r)/r^2
  { double s=4.3,d=1e-5; auto v=[&](double r){return (1+s*r)*std::exp(-s*r)/(r*r);}; double t=-(((v(1+d)-v(1-d))/(2*d))-v(1))/v(1)/3; printf("  Brinkman rotation: %.6f, from the velocity field %.6f\n",brinkmanRotation(s),t); CHECK(std::fabs(t/brinkmanRotation(s)-1)<1e-6,"Brinkman"); }
  printf("%d checks, %d failures\n",n_,fails); return fails!=0; }
