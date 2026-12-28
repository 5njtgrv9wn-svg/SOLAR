// Time-dependent capillary validation. Run through the production stepper.
// See docs/research/08-capillary.md for the protocol, theory and limits.
#include "../driver/contract.h"
#include "vof_exact.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <string_view>
#include <vector>

namespace {
constexpr double pi = std::numbers::pi;
constexpr int slip = 2, periodic = 6;

void require(bool passed, const char* message) {
  if (!passed) throw std::runtime_error(message);
}
struct Experiment {
  int n;
  solar::Setup grid;
  solar::State field;
  std::unique_ptr<solar::Stepper> solver;
  double initial = 0, max_drift = 0;

  Experiment(int size, bool wave, bool gpu, bool fp32) : n(size) {
    grid.single = fp32; grid.gpu = gpu;
    grid.periodic[0] = wave;
    grid.sigma = 1; grid.rho = {wave ? 1. : 1000., 1.};
    grid.patches.resize(8);
    for (int d : {0,1,2}) for (int i=0;i<=(d==1?1:n);++i) grid.lines[d].push_back(double(i)/n);
    grid.flags.resize(grid.size());
    for (int k=-3;k<n+3;++k) for (int j=-3;j<=3;++j) for (int i=-3;i<n+3;++i) {
      int f = j || k<0 || k>=n ? slip : (i<0 || i>=n) ? (wave?periodic:slip) : 0;
      grid.flags[grid.index(i,j,k)] = f;
    }
    field.resize(grid.size());
    solver = solar::make_stepper(grid);
  }
  template<class F> void cells(F f) const {
    for (int k=0;k<n;++k) for (int i=0;i<n;++i) f(i,k,grid.index(i,0,k));
  }
  double volume() const {
    double mass = 0;
    cells([&](int,int,size_t c){ mass += field.c[c]; });
    return mass;
  }
  void start() {
    initial = volume();
    solver->initialize(field);
  }
  void advance(double dt) {
    auto s = solver->step(dt);
    require(s.c_min>=0 && s.c_max<=1 && s.max_rate*dt<.5,"fraction or advective CFL");
    solver->download(field);
    max_drift = std::max(max_drift,std::abs(volume()/initial-1));
  }
  void budget() const {
    require(max_drift < (grid.single ? 2e-5 : 1e-7),"closed-domain volume drift");
  }
};

struct Drop { double jump, velocity, shape; };
Drop stationary(int n, bool gpu, bool fp32) {
  Experiment ex(n,false,gpu,fp32);
  constexpr double D=.5, density=1000;
  const double U=std::sqrt(1/(density*D)), end=.1*std::sqrt(density*D*D*D);
  const int steps=int(std::ceil(end/(.25*std::sqrt((density+1)/(2*pi*n*n*n)))));
  auto& f=ex.field;
  ex.cells([&](int i,int k,size_t c){
    f.c[c]=vof_reference::disk(i+.5-n*.5,k+.5-n*.5,D*.5*n);
  });
  const auto reference=f.c;
  ex.start();
  double speed=0;
  for (int it=0;it<steps;++it) {
    ex.advance(end/steps);
    ex.cells([&](int,int,size_t c){
      speed=std::max({speed,std::abs(f.u[0][c]),std::abs(f.u[2][c])});
    });
  }
  double inside=0,outside=0,shape=0;
  int in=0,out=0;
  ex.cells([&](int i,int k,size_t c){
    double r=std::hypot((i+.5)/n-.5,(k+.5)/n-.5);
    if (r<D/4) { inside+=f.p[c]; ++in; }
    if (r>3*D/4) { outside+=f.p[c]; ++out; }
    shape+=std::abs(f.c[c]-reference[c]);
  });
  double jump=inside/in-outside/out;
  Drop result{std::abs(jump*D/2-1),speed/U,shape/ex.initial};
  std::cout<<"drop N="<<n<<" steps="<<steps<<" jump="<<jump<<" Pa relErr="<<result.jump
           <<" peak/U="<<result.velocity<<" L1/area="<<result.shape<<" drift="<<ex.max_drift<<std::endl;
  ex.budget();
  return result;
}

struct Wave { double freq,rms; std::vector<double> history; };
Wave wave(int n,int factor,bool gpu,bool fp32) {
  Experiment ex(n,true,gpu,fp32);
  constexpr double k=2*pi, H=.5, a=.005;
  const double omega=std::sqrt(.5*k*k*k*std::tanh(k*H)), T=2*pi/omega;
  int count=factor*int(std::ceil(2.5*n*std::sqrt(double(n))));
  const double dt=T/count;
  std::vector<double> basis(n);
  for (int i=0;i<n;++i) basis[i]=std::cos(k*(i+.5)/n);
  ex.cells([&](int i,int z,size_t c){
    // Cell means of the initial cosine. Its nodes lie on cell edges.
    double eta=H+a*basis[i]*std::sin(pi/n)/(pi/n);
    ex.field.c[c]=std::clamp(n*eta-z,0.,1.);
  });
  auto amplitude = [&]() {
    double sum=0;
    ex.cells([&](int i,int z,size_t c){ sum+=basis[i]*(ex.field.c[c]-double(z<n/2)); });
    return 2*sum/(n*n);
  };
  double a0=amplitude(), err=0;
  ex.start();
  std::vector<double> crossing,hist{1};
  for (int step=1;step<=count;++step) {
    ex.advance(dt);
    double v=amplitude()/a0, prev=hist.back();
    if ((prev>0)!=(v>0)) crossing.push_back(dt*(step-1+prev/(prev-v)));
    hist.push_back(v);
    double dif=v-std::cos(omega*dt*step);
    err+=dif*dif;
  }
  require(crossing.size()==2,"expected two signed amplitude crossings in one wave period");
  double w=pi/(crossing[1]-crossing[0]);
  Wave result{std::abs(w/omega-1),std::sqrt(err/count),std::move(hist)};
  std::cout<<"wave N="<<n<<" steps="<<count<<" dt="<<dt<<" omega="<<w<<" theory="<<omega
           <<" relErr="<<result.freq<<" RMS="<<result.rms<<" A(T)/a="<<result.history.back()
           <<" drift="<<ex.max_drift<<std::endl;
  ex.budget();
  return result;
}
}
int main(int argc,char** argv) try {
  bool gpu=argc==2 && std::string_view(argv[1])=="--metal";
  bool single=gpu || (argc==2 && std::string_view(argv[1])=="--float");
  require(argc==1 || single,"usage: capillary-test [--metal|--float]");
  std::cout<<std::setprecision(8)<<"capillary "<<(gpu?"Metal":single?"CPU single":"CPU double")<<std::endl;
  auto coarse=stationary(24,gpu,single),fine=stationary(48,gpu,single);
  auto base=wave(24,1,gpu,single),half=wave(24,2,gpu,single),refined=wave(48,1,gpu,single);
  double diff=0;
  for (size_t j=1;j<base.history.size();++j) {
    double v=base.history[j]-half.history[2*j];
    diff+=v*v;
  }
  diff=std::sqrt(diff/(base.history.size()-1));
  std::cout<<"wave time refinement RMS difference="<<diff<<std::endl;
  require(coarse.jump<.04 && fine.jump<.015 && fine.jump<coarse.jump,"pressure jump or refinement");
  require(coarse.velocity<.1 && fine.velocity<.05,"peak velocity");
  require(coarse.shape<.005 && fine.shape<.005,"shape drift");
  require(base.freq<.08 && half.freq<.08 && refined.freq<.04,"wave frequency");
  require(base.rms<.2 && half.rms<.2 && refined.rms<.12 && refined.rms<base.rms,"wave amplitude or refinement");
  require(diff<.03,"wave time refinement");
  std::cout<<"PASS capillary\n";
} catch (const std::exception& e) {
  std::cerr<<"FAIL capillary: "<<e.what()<<"\n";
  return 1;
}
