#include "../driver/contract.h"
#include <algorithm>
#include <cmath>
#include <chrono>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <stdexcept>

using namespace solar;
namespace {
bool single = false, gpu = false;
constexpr int slip = 2, wall = 1, open = 3, periodic = 6, inflow = 5, outlet = 4;
void require(bool success, const char* message) {
  if (!success) throw std::runtime_error(message);
}

Setup box(int nx, int ny, int nz, std::array<int,6> bc) {
  Setup s;
  s.gpu = gpu; s.single = single; s.patches.resize(8*7);
  s.rho = {1.,1.};
  int n[] = {nx,ny,nz};
  for (int d=0;d<3;++d) {
    for (int i=0;i<=n[d];++i) s.lines[d].push_back(double(i)/(d==1 && ny==1 ? nx : n[d]));
    s.periodic[d] = bc[d*2] == periodic;
  }
  s.flags.resize(s.size());
  for (int k=-3;k<nz+3;++k) for (int j=-3;j<ny+3;++j) for (int i=-3;i<nx+3;++i) {
    int pos[] = {i,j,k}, f = 0;
    for (int d=0;d<3;++d) if (pos[d]<0 || pos[d]>=n[d]) {
      int side = 2*d + int(pos[d]>=n[d]);
      f = bc[side]==periodic ? periodic : bc[side]+16*(side+1);
      if (f!=periodic) break;
    }
    s.flags[s.index(i,j,k)] = f;
  }
  return s;
}

void hydrostatic(int ny, bool axisymmetric, bool closed, bool stretched) {
  auto s = box(32,ny,32,{slip,slip,slip,slip,slip,closed ? slip : open});
  s.axisymmetric = axisymmetric; s.rho = {1.,1000.}; s.gravity[2] = -9.81;
  if (stretched) for (double& z:s.lines[2]) z = z*(0.7+0.3*z);
  State q; q.resize(s.size());
  for (int k=0;k<32;k++) for (int j=0;j<ny;j++) for (int i=0;i<32;i++)
    q.c[s.index(i,j,k)] = double(k>=16);
  auto sim = make_stepper(s);
  sim->initialize(q); auto stats = sim->step(.002); sim->download(q);
  double err = 0, umax = 0;
  const auto& z = s.lines[2];
  double shift = closed ? q.p[s.index(0,0,31)] - 9.81*.5*(1-z[31]) : 0;
  for (int k=0;k<32;k++) for (int j=0;j<ny;j++) for (int i=0;i<32;i++) {
    auto c = s.index(i,j,k);
    double zc = .5*(z[k]+z[k+1]);
    double exact = 9.81*(1-zc+999*std::max(0.,z[16]-zc));
    err = std::max(err,std::abs(q.p[c]-shift-exact)/4905);
    for (int d=0;d<3;++d) umax = std::max(umax,std::abs(q.u[d][c]));
  }
  std::cout<<"hydrostatic ny="<<ny<<" axisym="<<axisymmetric<<" closed="<<closed
           <<" stretched="<<stretched<<" it="<<stats.pressure_iterations<<" res="<<stats.pressure_residual
           <<" div="<<stats.max_divergence<<" pErr="<<err<<" speed="<<umax<<std::endl;
  require(err<(single ? 3e-4 : 2e-8),"hydrostatic pressure");
  require(umax<(single ? 1e-4 : 1e-9),"hydrostatic velocity");
}
// A closed column starts from zero gauge pressure. With flat horizontal
// layers, viscosity and no-slip walls must leave hydrostatic rest intact.
void viscous_column(bool axisymmetric, bool layered) {
  constexpr int nx=32, nz=64, middle=nz/2;
  constexpr double h=.0008, dt=.000295, g=9.81;
  auto s=box(nx,1,nz,{axisymmetric ? slip : wall,wall,slip,slip,wall,wall});
  s.axisymmetric=axisymmetric;
  s.rho={1132.,967.}; s.mu={.00613,.299}; s.gravity[2]=-g;
  for (int d=0;d<3;++d) for (int i=0;i<=s.n(d);++i) s.lines[d][i]=h*i;
  State q; q.resize(s.size());
  for (int k=0;k<nz;++k) for (int i=0;i<nx;++i)
    q.c[s.index(i,0,k)]=double(layered && k<middle);
  auto sim=make_stepper(s);
  sim->initialize(q);
  double speed=0, drift=0, pe=0, pr=0, vr=0;
  for (int t=0;t<4;++t) {
    auto stats=sim->step(dt);
    sim->download(q);
    pr=std::max(pr,stats.pressure_residual);
    vr=std::max(vr,stats.viscous_residual);
    const double ref=q.p[s.index(0,0,nz-1)];
    for (int k=0;k<nz;++k) for (int i=0;i<nx;++i) {
      const auto c=s.index(i,0,k);
      const double heavy=layered ? std::max(0.,middle-k-.5) : 0.;
      const double exact=g*h*((nz-1-k)*s.rho[1]+heavy*(s.rho[0]-s.rho[1]));
      pe=std::max(pe,std::abs(q.p[c]-ref-exact)/(g*h*nz*s.rho[1]));
      drift=std::max(drift,std::abs(q.c[c]-double(layered && k<middle)));
      for (int d:{0,2}) speed=std::max(speed,std::abs(q.u[d][c]));
    }
  }
  std::cout<<"viscous column axisym="<<axisymmetric<<" layered="<<layered
           <<" speed="<<speed<<" ratio="<<speed/(g*dt)<<" pErr="<<pe
           <<" fraction="<<drift<<" pResidual="<<pr<<" viscResidual="<<vr<<std::endl;
  const double limit=single ? 2e-4 : 1e-7;
  require(speed/(g*dt)<limit && pe<limit,"viscous hydrostatic balance");
  require(drift<(single ? 1e-5 : 1e-10),"viscous hydrostatic interface");
  require(std::max(pr,vr)<=(single ? 2e-5 : 1e-9),"viscous column residuals");
}

void decay() {
  constexpr int n=24;
  auto s = box(16,1,n,{periodic,periodic,slip,slip,slip,slip});
  s.mu = {10.,10.};
  State q; q.resize(s.size());
  const double dt=.1, pi=std::numbers::pi;
  for (int k=0;k<n;k++) for (int i=0;i<=16;i++)
    q.u[0][s.index(i,0,k)] = std::cos(pi*(k+.5)/n);
  auto sim = make_stepper(s);
  sim->initialize(q); auto stats = sim->step(dt); sim->download(q);
  const double attenuation=1/(1+dt*10*4*n*n*std::pow(std::sin(pi/(2*n)),2));
  double err=0;
  for (int k=0;k<n;k++) for (int i=0;i<16;i++)
    err = std::max(err,std::abs(q.u[0][s.index(i,0,k)]-attenuation*std::cos(pi*(k+.5)/n)));
  std::cout<<"shear decay it="<<stats.viscous_iterations<<" res="<<stats.viscous_residual
           <<" err="<<err<<std::endl;
  require(err<(single ? 1e-4 : 1e-9),"implicit shear decay");
}
void couette(bool table) {
  auto s = box(16,1,16,{periodic,periodic,slip,slip,wall,wall});
  s.mu = {1.,table ? .1 : 5.}; s.patches[6*8] = 1.;
  if (table) s.shear[1] = {{std::log(.5),std::log(2.)},std::log(.5),1/std::log(4.)};
  State q; q.resize(s.size());
  for (int k=0;k<16;++k) for (int i=0;i<=16;++i) {
    auto c=s.index(i,0,k); double z=(k+.5)/16;
    q.c[c]=double(!table && k<8);
    q.u[0][c]=table ? z : (z<.5 ? z : .5+(z-.5)/5)/.6;
  }
  auto init = q;
  auto sim = make_stepper(s);
  sim->initialize(q); auto stats = sim->step(.01); sim->download(q);
  double err=0;
  for (int k=0;k<16;++k) for (int i=0;i<16;++i) {
    auto c=s.index(i,0,k); err=std::max(err,std::abs(q.u[0][c]-init.u[0][c]));
  }
  std::cout<<"couette table="<<table<<" shear="<<stats.max_shear<<" err="<<err<<std::endl;
  require(err<(single ? 1e-5 : 1e-12),"layered Couette");
  if (table) require(std::abs(stats.max_shear-1)<1e-6,"table shear rate");
}
// The two slopes are discontinuous but both give the same traction.
void shear_jump(int ny,bool reverse) {
  auto s=box(16,ny,16,{periodic,periodic,ny==1 ? slip : periodic,ny==1 ? slip : periodic,wall,wall});
  s.mu={2.,3.}; s.patches[6*8]=1.;
  s.shear[0]={{std::log(2.),std::log(.5)},std::log(.375),1/std::log(16.)};
  State q; q.resize(s.size());
  for (int k=0;k<16;++k) for (int j=0;j<ny;++j) for (int i=0;i<=16;++i) {
    auto c=s.index(i,j,k);
    double z=(k+.5)/16, lower=reverse?.5:1.5;
    q.c[c]=double((k<8)!=reverse);
    q.u[0][c]=lower*std::min(.5,z)+(2-lower)*std::max(0.,z-.5);
  }
  auto sim=make_stepper(s);
  auto init=q;
  sim->initialize(q);
  for (int step=0;step<6;++step) sim->step(1./256);
  sim->download(q);
  double err=0;
  for (int k=0;k<16;++k) for (int j=0;j<ny;++j) for (int i=0;i<16;++i) {
    auto c=s.index(i,j,k);
    err=std::max(err,std::abs(q.u[0][c]-init.u[0][c]));
  }
  std::cout<<"shear jump ny="<<ny<<" reverse="<<reverse<<" err="<<err<<std::endl;
  require(err<(single ? 1e-5 : 1e-11),"stationary shear-thinning Couette layers");
}
// Unit gap, moving upper wall, phase 1 above z=1/2. An odd grid has one
// half-filled cell. An even grid puts the interface on a shear edge.
void couette_stress(int n, std::array<double,2> mu, std::array<double,2> rho) {
  constexpr int nx=4;
  constexpr double lid=.001;
  auto s=box(nx,1,n,{periodic,periodic,slip,slip,wall,wall});
  s.mu=mu; s.rho=rho; s.patches[6*8]=lid;
  // Resolve one cell diffusion time in the phase with larger kinematic viscosity.
  const double dt=1/(n*n*std::max(mu[0]/rho[0],mu[1]/rho[1]));
  const double residual_limit=single ? 2e-5 : 1e-9;
  State q; q.resize(s.size());
  // Sum the cell resistances. Two adjoining half cells in series give
  // the harmonic edge law, including on either side of the mixed cell.
  Field viscosity(n);
  double resistance=0;
  for (int k=0;k<n;++k) {
    double a=std::clamp(k+1-.5*n,0.,1.);
    viscosity[k]=a*mu[0]+(1-a)*mu[1];
    double layer=1/(n*viscosity[k]);
    for (int i=0;i<=nx;++i) {
      auto c=s.index(i,0,k);
      q.c[c]=a; q.u[0][c]=resistance+.5*layer;
    }
    resistance+=layer;
  }
  for (double& u:q.u[0]) u*=lid/resistance;
  const auto initial=q;
  auto sim=make_stepper(s); sim->initialize(q);
  const double harmonic=2/(1/mu[0]+1/mu[1]), arithmetic=.5*(mu[0]+mu[1]);
  const double sharp=lid*harmonic, expected=1/(1-(n%2)*(1-harmonic/arithmetic)/n);
  double drift=0, stress_error=0;
  for (int step=0;step<2;++step) {
    auto st=sim->step(dt); sim->download(q);
    require(dt*st.max_rate<.5,"Couette stress CFL");
    require(st.viscous_residual<=residual_limit,"Couette stress residual");
    for (int i=0;i<nx;++i) {
      double previous=0;
      for (int k=0;k<=n;++k) {
        double u=lid;
        if (k<n) {
          auto c=s.index(i,0,k);
          require(q.c[c]==initial.c[c],"Couette layer fraction");
          u=q.u[0][c];
          drift=std::max({drift,std::abs(u-initial.u[0][c])/lid,std::abs(q.u[2][c])/lid});
        }
        // Reconstruct traction from the returned velocities at every
        // interior edge and both walls, where the distance is h/2.
        double inv_mu=(k>0 ? 1/viscosity[k-1] : 0)+(k<n ? 1/viscosity[k] : 0);
        double tau=2*n*(u-previous)/inv_mu;
        stress_error=std::max(stress_error,std::abs(tau/sharp-expected));
        previous=u;
      }
    }
  }
  double wall_tau=2*n*mu[1]*q.u[0][s.index(0,0,0)];
  std::cout<<"Couette stress n="<<n<<" mu="<<mu[0]<<","<<mu[1]<<" sharp="<<sharp
           <<" wall="<<wall_tau<<" excess="<<wall_tau/sharp-1<<" expected="<<expected-1
           <<" max_error="<<stress_error<<" drift="<<drift<<std::endl;
  require(drift<(single ? 1e-6 : 1e-12),"Couette steady profile");
  require(stress_error<(single ? 1e-5 : 1e-12),"Couette traction ratio");
  // An exact equilibrium can pass the initial residual check without CG.
  // Perturb one row and verify that the implicit solve damps the peak.
  for (int i=0;i<=nx;++i) q.u[0][s.index(i,0,n/2)]+=.1*lid;
  sim->set_velocity(q.u);
  auto st=sim->step(dt); sim->download(q);
  auto c=s.index(0,0,n/2);
  double peak=(q.u[0][c]-initial.u[0][c])/lid;
  require(st.viscous_iterations>0 && st.viscous_residual<=residual_limit,"Couette perturbation solve");
  require(peak>0 && peak<.1,"Couette perturbation damping");
}
void inflow_budget() {
  auto s=box(16,1,16,{inflow,outlet,slip,slip,slip,slip});
  s.patches[8]=.25; s.patches[11]=1;
  s.rho={1000.,1.};
  State q; q.resize(s.size());
  for (int i=0;i<=16;++i) for (int k=0;k<16;++k)
    q.u[0][s.index(i,0,k)]=.25;
  auto sim=make_stepper(s); sim->initialize(q);
  double net=0;
  for (int n=0;n<6;++n) net+=sim->step(.05).net_volume_in;
  sim->download(q);
  double vol=0;
  for (int k=0;k<16;++k) for (int i=0;i<16;++i)
    vol+=q.c[s.index(i,0,k)]/4096;
  double expected=.25*.05*6/16;
  std::cout<<"inflow volume="<<vol<<" net="<<net<<std::endl;
  require(std::max(std::abs(vol-expected),std::abs(net-expected))<(single?1e-8:1e-14),"open boundary phase budget");
}
void conservation() {
  // A transverse shear crossing a material jump tests momentum conservation
  // more strictly than advection with a constant velocity.
  constexpr int n=21;
  auto s=box(n,1,n,{periodic,periodic,slip,slip,periodic,periodic});
  s.rho={1000.,1.};
  State q; q.resize(s.size());
  for (int k=0;k<n;k++) for(int i=0;i<n;i++) {
    auto c=s.index(i,0,k);
    q.c[c]=double((k-7)*(k-7)+(i-7)*(i-7)<25);
    q.u[0][c]=.2+.1*std::sin(2*std::numbers::pi*k/n);
    q.u[2][c]=.18+.1*std::cos(2*std::numbers::pi*i/n);
  }
  auto momentum=[&](int d) {
    double result=0;
    for (int k=0;k<n;k++) for(int i=0;i<n;i++) {
      auto c=s.index(i,0,k);
      auto l=s.index((i+n-(d==0))%n,0,(k+n-(d==2))%n);
      result+=(1+999*.5*(q.c[c]+q.c[l]))*q.u[d][c];
    }
    return result;
  };
  double x=momentum(0),z=momentum(2);
  auto sim=make_stepper(s); sim->initialize(q);
  Stats st;
  for(int i=0;i<4;i++) st=sim->step(.02);
  sim->download(q);
  double err=std::max(std::abs(momentum(0)/x-1),std::abs(momentum(2)/z-1));
  std::cout<<"periodic momentum err="<<err<<" div="<<st.max_divergence<<" it="<<st.pressure_iterations<<std::endl;
  require(err<(single ? 4e-6:1e-11),"periodic integral momentum");
  require(st.max_divergence<(single ? 2e-4:1e-8),"odd periodic pressure projection");
}
// Convergence targets are specified before these runs. All three channels
// start from rest. The x-periodic solution is independent of x and has no
// normal velocity, so layer weights must stay fixed throughout the evolution.
enum class Profile { poiseuille, couette, power };
double profile_error(Profile kind, int n) {
  constexpr int nx=4, iterations=48;
  constexpr double dt=25., forcing=1e-4, lid=.001, exponent=.8, consistency=2.;
  bool power=kind==Profile::power, driven=kind==Profile::couette;
  double h=driven ? .375 : .5;
  auto s=box(nx,1,n,{periodic,periodic,slip,slip,wall,wall});
  s.rho={1000.,1.}; s.mu={10.,.1};
  s.patches[6*8]=driven ? lid : 0;
  s.gravity[0]=driven ? 0 : forcing;
  if (power) {
    auto viscosity=[&](double g) { return std::log(consistency)+(exponent-1)*std::log(g); };
    s.shear[0]={{viscosity(1e-8),viscosity(.1)},std::log(1e-8),1/std::log(1e7)};
  }
  State q; q.resize(s.size());
  for (int k=0;k<n;++k) for (int i=0;i<nx;++i)
    q.c[s.index(i,0,k)]=power ? 1. : std::clamp(h*n-k,0.,1.);
  State initial=q;
  auto sim=make_stepper(s); sim->initialize(q);
  Stats st; double rate=0;
  for (int step=0;step<iterations;++step) {
    st=sim->step(dt); rate=std::max(rate,st.max_rate);
    if (step==iterations-2) sim->download(q);
  }
  State end; sim->download(end);
  double err2=0, ref2=0, diff2=0;
  double r=h/s.mu[0]+(1-h)/s.mu[1];
  double b0=s.rho[0]*s.gravity[0], b1=s.rho[1]*s.gravity[0];
  double tau=(s.patches[6*8]+.5*b0*h*h/s.mu[0]+
              (b0*h*(1-h)+.5*b1*(1-h)*(1-h))/s.mu[1])/r;
  auto exact=[&](double z) {
    if (power) {
      double p=1+1/exponent;
      return std::pow(b0/consistency,1/exponent)*(std::pow(.5,p)-std::pow(std::abs(z-.5),p))/p;
    }
    double y=std::min(z,h), t=std::max(z-h,0.);
    return (tau-.5*b0*y)*y/s.mu[0]+(tau-b0*h-.5*b1*t)*t/s.mu[1];
  };
  for (int k=0;k<n;++k) for (int i=0;i<nx;++i) {
    auto c=s.index(i,0,k);
    double v=exact((k+.5)/n);
    err2+=std::pow(v-end.u[0][c],2);
    ref2+=v*v;
    diff2+=std::pow(q.u[0][c]-end.u[0][c],2);
    require(std::abs(initial.c[c]-end.c[c])<1e-12,"layer profile drift");
  }
  double rel=std::sqrt(err2/ref2), change=std::sqrt(diff2/ref2);
  std::cout<<(power?"power-law Poiseuille":driven?"two-layer Couette":"two-layer Poiseuille")
           <<" n="<<n<<" relative_L2="<<rel<<" final_change="<<change
           <<" shear="<<st.max_shear<<" peak_CFL="<<rate*dt<<" stress_res="<<st.viscous_residual<<std::endl;
  require(rate*dt<.5,"channel CFL");
  require(change<1e-6,"channel steady-state convergence");
  if (power) require(st.max_shear>1e-3 && st.max_shear<.1,"dynamic shear table");
  return rel;
}
void profiles() {
  for (auto kind:{Profile::poiseuille,Profile::couette,Profile::power}) {
    bool driven=kind==Profile::couette, layered=kind==Profile::poiseuille;
    std::array<int,3> sizes=driven ? std::array{12,28,60} : std::array{16,32,64};
    double previous=0; int old=0;
    for (int n:sizes) {
      double error=profile_error(kind,n);
      if (old) {
        double order=std::log(previous/error)/std::log(double(n)/old);
        std::cout<<"  observed order "<<order<<std::endl;
        require(order>=(layered ? 1.8 : driven ? .75 : 0.),"channel convergence order");
      }
      previous=error; old=n;
    }
    require(previous<(layered ? .002 : .02),"finest channel error");
  }
}
void coupled(int n, int steps) {
  auto s=box(n,1,2*n,{slip,slip,slip,slip,wall,wall});
  for (double& z:s.lines[2]) z*=2;
  s.rho={1000.,100.}; s.mu={10.,1.}; s.sigma=24.5; s.gravity[2]=-.98;
  State q; q.resize(s.size());
  double init=0;
  for (int k=0;k<2*n;++k) for (int i=0;i<n;++i) {
    double v=0;
    for(int a=0;a<8;++a) for(int b=0;b<8;++b)
      v+=double(std::hypot(i+(a+.5)/8-.5*n,k+(b+.5)/8-.5*n)>.25*n)/64;
    q.c[s.index(i,0,k)]=v; init+=1-v;
  }
  auto sim=make_stepper(s); sim->initialize(q);
  auto start=std::chrono::steady_clock::now(); int pressure=0, stress=0;
  Stats st;
  double dt=.002, peak_div=0, peak_cfl=0;
  for(int i=0;i<steps;++i) {
    st=sim->step(dt);
    peak_div=std::max(peak_div,st.max_divergence);
    peak_cfl=std::max(peak_cfl,dt*st.max_rate);
    pressure+=st.pressure_iterations; stress+=st.viscous_iterations;
  }
  auto end=std::chrono::steady_clock::now();
  sim->download(q);
  double vol=0, z=0, speed=0;
  int crossings=0;
  for (int i=0;i<n;++i) {
    int count=0; bool inside=false;
    for(int k=0;k<2*n;++k) {
      auto c=s.index(i,0,k);
      double v=1-q.c[c]; vol+=v;
      z+=v*(k+.5)/n;
      speed+=v*.5*(q.u[2][c]+q.u[2][s.index(i,0,k+1)]);
      if((v>.5)!=inside) { inside=!inside; ++count; }
    }
    crossings=std::max(crossings,count);
  }
  std::cout<<"coupled "<<n<<"x"<<2*n<<" elapsed="<<std::chrono::duration<double>(end-start).count()
           <<" time="<<steps*dt<<" pressure_it="<<double(pressure)/steps<<" viscous_it="<<double(stress)/steps
           <<" peak_div="<<peak_div<<" final_res="<<st.pressure_residual
           <<" peak_CFL="<<peak_cfl<<" dV="<<vol/init-1<<" z="<<z/vol<<" w="<<speed/vol<<" crossings="<<crossings<<std::endl;
  require(peak_cfl<.5,"coupled CFL");
  require(std::abs(vol/init-1)<(single ? 5e-5:1e-8),"coupled volume balance");
}
void periodic_shear(int ny, int phase) {
  auto s=box(16,ny,16,{periodic,periodic,ny==1 ? slip : periodic,ny==1 ? slip : periodic,periodic,periodic});
  s.mu={1.,1.};
  s.shear[phase]={{std::log(4.),std::log(.25)},std::log(.125),1/std::log(64.)};
  State q; q.resize(s.size());
  // A uniform translation has no shear, including across every periodic seam.
  // Binary fractions avoid velocity roundoff in this zero-gradient test.
  for (int k=0;k<16;++k) for (int j=0;j<ny;++j) for (int i=0;i<16;++i) {
    auto c=s.index(i,j,k);
    q.c[c]=double(phase==0);
    q.u[0][c]=.25; q.u[2][c]=-.125;
    if (ny!=1) q.u[1][c]=.0625;
  }
  auto sim=make_stepper(s);
  sim->initialize(q);
  double peak=0;
  for (int step=0;step<6;++step)
    peak=std::max(peak,sim->step(1./256).max_shear);
  std::cout<<"periodic shear ny="<<ny<<" phase="<<phase+1<<" peak="<<peak<<std::endl;
  require(peak==0,"uniform periodic flow must have zero shear");
}
void transport(int ny) {
  auto s=box(16,ny,16,{periodic,periodic,ny==1 ? slip : periodic,ny==1 ? slip : periodic,periodic,periodic});
  s.rho={1000.,1.}; s.mu={.01,.00002};
  State q; q.resize(s.size());
  Vec3 vel={.2,ny==1 ? 0. : .1,-.3}; double mass=0;
  for (int k=0;k<16;++k) for (int j=0;j<ny;++j) for (int i=0;i<16;++i) {
    auto c=s.index(i,j,k);
    q.c[c]=double(i<6 && k<8 && j<4); mass+=q.c[c];
    for (int d=0;d<3;++d) q.u[d][c]=vel[d];
  }
  auto sim = make_stepper(s);
  sim->initialize(q); for (int t=0;t<5;++t) sim->step(.03);
  sim->download(q);
  double err=0, final=0;
  for (int k=0;k<16;++k) for (int j=0;j<ny;++j) for (int i=0;i<16;++i) {
    auto c=s.index(i,j,k); final+=q.c[c];
    for (int d=0;d<3;++d) err=std::max(err,std::abs(q.u[d][c]-vel[d]));
  }
  std::cout<<"uniform momentum ny="<<ny<<" err="<<err<<" dV="<<final-mass<<std::endl;
  require(err<(single ? 1e-6 : 1e-13),"uniform velocity");
  require(std::abs(final/mass-1)<(single ? 1e-6 : 1e-13),"periodic volume");
}
}
int main(int argc, char** argv) try {
  std::string mode = argc>=2 ? argv[1] : "double";
  gpu=mode=="gpu"; single=gpu || mode=="float";
  std::cout<<std::setprecision(6)<<"flow tests "<<mode<<std::endl;
  if (mode=="profiles") { profiles(); return 0; }
  if (argc>2) { coupled(std::stoi(argv[2]), argc>3 ? std::stoi(argv[3]) : 25); return 0; }
  hydrostatic(1,false,false,false);
  hydrostatic(1,true,true,true);
  hydrostatic(8,false,true,false);
  for (bool axis:{false,true}) for (bool layers:{false,true}) viscous_column(axis,layers);
  decay(); couette(false); couette(true); transport(1); transport(8); inflow_budget(); conservation();
  periodic_shear(1,0); periodic_shear(8,1);
  for (bool reverse:{false,true}) { shear_jump(1,reverse); shear_jump(8,reverse); }
  for (int n:{16,17,25,33}) couette_stress(n,{1.,10.},{100.,1000.});
  for (int n:{20,21,25}) couette_stress(n,{.00613,.299},{1132.,967.});
  return 0;
} catch(const std::exception& e) {
  std::cerr<<"FAIL "<<e.what()<<'\n'; return 1;
}
