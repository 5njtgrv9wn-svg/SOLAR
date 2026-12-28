// Direct integrator checks. The independent Riemann sampling oracle is in
// riemann_reference.py. No case parser, geometry generator or files required.
#include "../driver/riemann.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <numbers>
#include <stdexcept>

namespace {
using namespace solar::shock;
bool single=false,metal=false;
void expect(bool ok,const char* why) {if (!ok) throw std::runtime_error(why);}
Config box(int nx,int ny=1,int nz=1,int bc=4) {
  Config cfg;
  cfg.eos={EOS{1.67,0},EOS{1.4,0}};
  auto& g=cfg.grid;
  g.gpu=metal; g.single=single;
  int n[]={nx,ny,nz};
  for (int d=0;d<3;++d) {
    for (int i=0;i<=n[d];++i) g.lines[d].push_back(double(i)/n[d]);
    g.periodic[d]=bc==6 && n[d]>1;
  }
  g.flags.assign(g.size(),bc);
  for (int k=0;k<nz;++k) for(int j=0;j<ny;++j) for(int i=0;i<nx;++i)
    g.flags[g.index(i,j,k)]=0;
  return cfg;
}

Seven make(const Config& cfg,double m1,double m2,double alpha,double p,double u,double v=0,double w=0) {
  double rho=m1+m2,e=.5*rho*(u*u+v*v+w*w);
  for (int i=0;i<2;++i) {
    const auto gas=cfg.eos[i];
    e+=(i==0?alpha:1-alpha)*(p+gas.gamma*gas.pinf)/(gas.gamma-1);
  }
  return {m1,m2,rho*u,rho*v,rho*w,e,alpha};
}
double pressure(const Config& cfg,const Fields& q,size_t c) {
  double a=0,b=0,rho=q[M1][c]+q[M2][c];
  for (int i=0;i<2;++i) {
    auto gas=cfg.eos[i];
    double k=(i==0?q[ALPHA][c]:1-q[ALPHA][c])/(gas.gamma-1);
    a+=k; b+=k*gas.gamma*gas.pinf;
  }
  double e=q[ENERGY][c];
  for (int i=MX;i<=MZ;++i) e-=.5*q[i][c]*q[i][c]/rho;
  return (e-b)/a;
}
template<class F> void cells(const Config& cfg,F f) {
  const auto& g=cfg.grid;
  for (int k=0;k<g.n(2);++k) for (int j=0;j<g.n(1);++j) for(int i=0;i<g.n(0);++i)
    f(g.index(i,j,k),i,j,k);
}
template<class F> Fields initial(const Config& cfg,F values) {
  Fields q;
  for (auto& v:q) v.resize(cfg.grid.size());
  cells(cfg,[&](size_t c,int i,int j,int k) {
    Seven w=values((i+.5)/cfg.grid.n(0),(j+.5)/cfg.grid.n(1),(k+.5)/cfg.grid.n(2));
    for(int m=0;m<7;++m) q[m][c]=w[m];
  });
  return q;
}
struct Diagnostics {
  int steps=0,fallback=0,retries=0,repairs=0;
  double alpha_mean=0,min_pressure=1e200,balance=0;
};
Diagnostics advance(const Config& cfg,Fields& q,double end) {
  auto solver=make_integrator(cfg);
  solver->initialize(q);
  Fields start; solver->download(start);
  Diagnostics d;
  Seven input{};
  double t=0;
  while (t<end) {
    const auto r=solver->step(end-t);
    expect(++d.steps<10000 && r.dt>0,"time integration stalled");
    expect(r.dt*r.rate<=cfg.cfl*(1+1e-12),"stage CFL");
    expect(r.alpha_min>=0 && r.alpha_max<=1 && r.min_m1>=0 && r.min_m2>=0,"admissibility");
    expect(r.min_c2>0 && (r.min_p>0 || !cfg.pressure_repair),"positive shifted pressure");
    d.repairs+=r.repairs; d.retries+=r.retries; d.fallback+=r.first_order && cfg.order==2;
    d.min_pressure=std::min(d.min_pressure,r.min_p);
    for(int m=0;m<6;++m) input[m]+=r.influx[m];
    t+=r.dt;
  }
  solver->download(q);
  Seven diff{},norm{};
  double count=cfg.grid.n(0)*cfg.grid.n(1)*cfg.grid.n(2);
  double volume=1/count;
  for (auto& axis:cfg.grid.lines) volume*=axis.back()-axis.front();
  cells(cfg,[&](size_t c,int,int,int) {
    d.alpha_mean+=q[ALPHA][c]/count;
    for(int m=0;m<6;++m) {
      diff[m]+=(q[m][c]-start[m][c])*volume;
      norm[m]+=(std::abs(q[m][c])+std::abs(start[m][c]))*volume;
    }
  });
  for(int m=0;m<6;++m) {
    double err=std::abs(diff[m]-input[m])/std::max({1.,norm[m],std::abs(input[m])});
    d.balance=std::max(d.balance,err);
  }
  std::cout<<" steps="<<d.steps<<" low="<<d.fallback<<" retries="<<d.retries<<" repairs="<<d.repairs<<" balance="<<d.balance;
  expect(d.balance<(cfg.grid.single ? 4e-5:5e-11),"conserved integral minus integrated boundary transport");
  return d;
}
void contact(bool liquid,double speed,int order) {
  auto cfg=box(100); cfg.order=order;
  if (liquid) cfg.eos[0]={6.12,343e6};
  auto q=initial(cfg,[&](double x,double,double) {
    return x<.5 ? make(cfg,liquid?1000.:.19,0,1,101325,speed) : make(cfg,0,1.204,0,101325,speed);
  });
  std::cout<<"contact liquid="<<liquid<<" speed="<<speed<<" order="<<order;
  auto d=advance(cfg,q,.00025);
  double dp=0,du=0;
  cells(cfg,[&](size_t c,int,int,int) {
    dp=std::max(dp,std::abs(pressure(cfg,q,c)/101325-1));
    du=std::max(du,std::abs(q[MX][c]/(q[M1][c]+q[M2][c])-speed));
  });
  double volume=std::abs(d.alpha_mean-(.5+speed*.00025));
  std::cout<<" p_error="<<dp<<" u_error="<<du<<" volume_error="<<volume<<std::endl;
  expect(dp<(single?5e-5:5e-9) && du<(single?.01:1e-7),"moving contact equilibrium");
  expect(volume<(single?5e-6:1e-11),"advected phase volume");
}

double sine(int n,int order) {
  auto cfg=box(n,1,1,6); cfg.order=order;
  auto alpha=[](double x) {return .45+.3*std::sin(2*std::numbers::pi*x);};
  auto q=initial(cfg,[&](double x,double,double){
    double a=alpha(x);return make(cfg,.4*a,1-a,a,1,.7);
  });
  std::cout<<"sine n="<<n<<" order="<<order;
  auto d=advance(cfg,q,.15);
  double err=0;
  cells(cfg,[&](size_t c,int i,int,int) {err+=std::abs(q[ALPHA][c]-alpha((i+.5)/n-.15*.7))/n;});
  std::cout<<" L1="<<err<<std::endl;
  expect(!d.fallback,"smooth solution fallback");
  return err;
}

void dilute() {
  auto cfg=box(32); cfg.order=1;
  auto q=initial(cfg,[&](double x,double,double) {
    return x<.5?make(cfg,0.,1.,0.,1.,0.):make(cfg,0.,.001,0.,1.e-8,0.);
  });
  // The average-speed HLLC fan initially has S_R < s, independent of dt.
  std::cout<<"dilute downstream gas";
  auto d=advance(cfg,q,.005);
  std::cout<<" min_p="<<d.min_pressure<<std::endl;
  expect(d.min_pressure>0 && d.repairs==0,"dilute front");
}

void reject_inputs() {
  auto throws=[](auto test) {
    try {test();} catch (const std::invalid_argument&) {return true;}
    return false;
  };
  auto cfg=box(10);
  auto solver=make_integrator(cfg);
  auto q=initial(cfg,[&](double,double,double){return make(cfg,0.,1.,0.,1.,0.);});
  size_t c=cfg.grid.index(4,0,0);
  q[ALPHA][c]=1.01;
  expect(throws([&](){solver->initialize(q);}),"reject invalid initial fraction");
  q[ALPHA][c]=0.; q[M1][c]=-.1;
  expect(throws([&](){solver->initialize(q);}),"reject negative initial partial mass");
  q[M1][c]=0.; q[ENERGY][c]=-1.;
  expect(throws([&](){solver->initialize(q);}),"reject negative initial pressure");
  cfg.grid.gpu=false;
  cfg.grid.flags[c]=1;
  expect(throws([&](){make_integrator(cfg);}),"reject solid masks");
  cfg.grid.flags[c]=0;
  cfg.grid.single=true; cfg.eos[1].pinf=1.e8;
  expect(throws([&](){make_integrator(cfg);}),"require binary64 stiffened gas");
}

void periodic3d() {
  auto cfg=box(16,8,12,6);
  auto q=initial(cfg,[&](double x,double y,double z) {
    bool gas=x<.4 && y<.5 && z<.7;
    return make(cfg,gas?.2:0.,gas?0.:1.,gas?1.:0.,1.,.5,-.25,.3);
  });
  std::cout<<"periodic 3D";
  auto d=advance(cfg,q,.04);
  double dp=0;
  cells(cfg,[&](size_t c,int,int,int) {dp=std::max(dp,std::abs(pressure(cfg,q,c)-1));});
  std::cout<<" p_error="<<dp<<" volume="<<d.alpha_mean<<std::endl;
  expect(dp<(single?1e-5:1e-12) && std::abs(d.alpha_mean-.125)<(single?2e-6:1e-12),"3D periodic contact");
}
void closed2d() {
  auto cfg=box(36,1,24,1);
  auto q=initial(cfg,[&](double x,double,double z) {
    return make(cfg,0,1.,0,std::hypot(x-.18,z-.12)<.16?2.:1.,0.);
  });
  std::cout<<"reflecting 2D";
  auto d=advance(cfg,q,.1);
  std::cout<<" min_p="<<d.min_pressure<<std::endl;
  expect(d.alpha_mean==0 && d.min_pressure>.4,"2D reflecting blast");
}

// Cross-backend trajectory check through refraction at a curved interface.
// Experimental feature speeds require a far finer grid and separate analysis.
void bubble() {
  auto cfg=box(130,1,18);
  for (double& x:cfg.grid.lines[0]) x=.325*x-.175;
  for (double& z:cfg.grid.lines[2]) z*=.0445;
  for(int i=0;i<130;++i) for (int k:{-1,18}) cfg.grid.flags[cfg.grid.index(i,0,k)]=2;
  auto q=initial(cfg,[&](double x,double,double z) {
    x=.325*x-.175; z*=.0445;
    if (x>.05) return make(cfg,0.,1.658,0.,159060,-114.49);
    if (std::hypot(x,z)<.025) return make(cfg,.158,.061,.95,101325,0.);
    return make(cfg,0.,1.204,0.,101325,0.);
  });
  auto ref=q;
  std::cout<<"curved contact and shock";
  auto d=advance(cfg,q,.00012);
  std::cout<<" min_p="<<d.min_pressure<<std::endl;
  expect(d.min_pressure>50000 && d.repairs==0,"two-gas shock impact");
  if (single) {
    auto full=cfg;
    full.grid.single=false; full.grid.gpu=false;
    std::cout<<"  double baseline";
    advance(full,ref,.00012);
    double dp=0,da=0;
    cells(cfg,[&](size_t c,int,int,int) {
      dp+=std::abs(pressure(cfg,q,c)-pressure(cfg,ref,c))/(101325.*130*18);
      da+=std::abs(q[ALPHA][c]-ref[ALPHA][c])/(130*18);
    });
    std::cout<<" mean differences p/atm="<<dp<<" alpha="<<da<<std::endl;
    expect(dp<.002 && da<.0002,"two-gas pressure and volume fraction agreement");
  }
}

void strong(bool wong,int order,int n,bool raw=false,bool diagnostics=false) {
  auto cfg=box(n); cfg.order=order; cfg.pressure_repair=!raw;
  cfg.eos[0]=wong?EOS{6.12,343e6}:EOS{4.4,6e8};
  const double length=wong?1.5:1.,end=.00024;
  for (auto& x:cfg.grid.lines[0]) x*=length;
  auto q=initial(cfg,[&](double x,double,double) {
    bool left=x*length<(wong?.8:.7);
    if (wong) return left ? make(cfg,1000,1e-8,1.-1e-8,1e9,0) : make(cfg,1e-8,20.,1e-8,1e5,0);
    return left ? make(cfg,1000,0.,1.,1e9,0) : make(cfg,0.,5.,0.,1e5,0);
  });
  std::cout<<(wong?"Wong":"Guisset")<<" order="<<order<<" n="<<n;
  auto d=advance(cfg,q,end);
  double x0=wong?.8:.7, star=wong?482.705670:491.165443;
  double shock=wong?591.089482:633.591073;
  double xs=x0+shock*end,xc=x0+star*end;
  double contact=0,front=0;
  cells(cfg,[&](size_t c,int i,int,int) {
    if (q[ALPHA][c]>.5) contact=(i+1.)*length/n;
    if (pressure(cfg,q,c)>(wong?2.95e6:8.8e5)) front=(i+1.)*length/n;
  });
  std::cout<<" min_p="<<d.min_pressure<<" contact="<<contact<<" shock="<<front<<std::endl;
  if (raw || diagnostics) return;
  expect(d.min_pressure>0,"positive absolute pressure");
  expect(std::abs(contact-xc)<.025 && std::abs(front-xs)<.025,"liquid and gas wave locations");
}
}
int main(int argc,char** argv) try {
  std::string mode=argc>1?argv[1]:"double";
  metal=mode=="gpu"; single=metal || mode=="float";
  std::cout<<"compressible tests "<<mode<<std::endl;
  if (mode=="raw" || mode=="series") {
    for(int order:{1,2}) for(int r:{1,2,4}) {
      strong(false,order,r*250,mode=="raw",true); strong(true,order,r*300,mode=="raw",true);
    }
    return 0;
  }
  contact(false,0,1); contact(false,-10,2);
  for (int order:{1,2}) {
    double coarse=sine(32,order), medium=sine(64,order), fine=sine(128,order);
    double rate=std::log2(std::min(coarse/medium,medium/fine));
    std::cout<<"minimum L1 order "<<rate<<std::endl;
    expect(rate>(order==1?.8:1.6),"smooth convergence order");
  }
  reject_inputs(); dilute(); periodic3d(); closed2d(); bubble();
  if (!single) for(int order:{1,2}) {
    contact(true,0,order); contact(true,10,order); contact(true,-10,order);
    strong(false,order,1000); strong(true,order,1200);
  }
  return 0;
} catch (const std::exception& e) {
  std::cerr<<"FAIL "<<e.what()<<'\n'; return 1;
}
