// Shared first-order HLLC and second-order SSPRK2 driver, fully resident
// device states. The host receives only reductions unless fields are requested.
#include "../driver/riemann.h"
#include "../base/device.h"
#include "../base/kernel.h"
#include <sstream>
#include <type_traits>

namespace solar::shock {
namespace fp32 {
using real=float;
using Args=ArgsOf<real>;
using namespace std;
#include "hllc.h"
static CpuTable<real> table() {
  CpuTable<real> t;
#include "hllc.reg"
  return t;
}
}
namespace fp64 {
using real=double;
using Args=ArgsOf<real>;
using namespace std;
#include "hllc.h"
static CpuTable<real> table() {
  CpuTable<real> t;
#include "hllc.reg"
  return t;
}
}
namespace {
void require(bool cond,const char* why) {
  if (!cond) throw std::invalid_argument(why);
}

template<class T> void set_eos(ArgsOf<T>& a,const std::array<EOS,2>& eos) {
  for (int m=0;m<2;++m) {
    auto e=eos[m];
    require(e.gamma>1 && e.pinf>=0 && std::isfinite(e.gamma+e.pinf),"invalid stiffened gas parameters");
    a.r[m]=T(1/(e.gamma-1));
    a.r[m+2]=T(e.gamma*e.pinf/(e.gamma-1));
  }
}

// A positive input pressure can be lost when total energy rounds to
// kinetic energy. Test both the kernel arithmetic and the host wave bound
// on the rounded state, even for a dry run without allocated device buffers.
template<class T> auto initial_cell(const ArgsOf<T>& a,const Fields& v,size_t n,double* vmax=nullptr) {
  std::conditional_t<std::is_same_v<T,float>,fp32::Flow7,fp64::Flow7> q;
  for (int m=0;m<7;++m) q.v[m]=T(v[m][n]);
  auto fail=[&]() {
    int sx=a.n[0]+6,sy=a.n[1]+6;
    std::ostringstream message;
    message<<"invalid initial HLLC state, pressure or sound speed at cell ("
           <<int(n%sx)-3<<','<<int(n/sx%sy)-3<<','<<int(n/sx/sy)-3<<')';
    if constexpr (std::is_same_v<T,float>)
      message<<" in single precision. Check input scales or use CPU double precision.";
    throw std::invalid_argument(message.str());
  };
  T p_device{},c2_device{};
  if (!state_test(a,q,p_device,c2_device) || !(p_device>0)) fail();
  double rho=double(q.v[0])+q.v[1],b=q.v[6];
  double A=b*a.r[0]+(1-b)*a.r[1],B=b*a.r[2]+(1-b)*a.r[3];
  double speed2=0,velocity[3];
  for (int d=0;d<3;++d) {
    velocity[d]=q.v[2+d]/rho;
    speed2+=velocity[d]*velocity[d];
  }
  double p=(q.v[5]-B-.5*rho*speed2)/A;
  double c2=((1+A)*p+B)/(rho*A);
  if (!(p>0 && c2>0 && std::isfinite(c2))) fail();
  if (vmax) for (int d=0;d<3;++d) if (a.n[d]>1)
    vmax[d]=std::max(vmax[d],std::abs(velocity[d])+std::sqrt(c2));
  return q;
}

template<class T> class Solver final : public Integrator {
  using Args=ArgsOf<T>;
  Args a;
  std::unique_ptr<Device<T>> dev;
  int ext[3]{},stride=0,rows=0,order;
  size_t padded;
  double cfl,rate=0;
  bool repair;
  Buffer initial,mid,next,prim,mapping,flux[3],test,out;

  int at(int i,int j,int k) const {
    return (i+2)+(j+(a.n[1]>1?2:0))*a.i[1]+(k+(a.n[2]>1?2:0))*a.i[2];
  }
  size_t host(int i,int j,int k) const {
    return size_t(i+3)+size_t(a.n[0]+6)*(size_t(j+3)+size_t(a.n[1]+6)*size_t(k+3));
  }
  template<typename F> void interior(F f) const {
    for (int k=0;k<a.n[2];++k) for (int j=0;j<a.n[1];++j) for (int i=0;i<a.n[0];++i)
      f(at(i,j,k),host(i,j,k));
  }
  void build_map(const Setup& g) {
    // Interior cells are copied directly. Directional slopes need two ghosts
    // on each active axis. Edges outside two sides never enter a stencil.
    int* map=mapping.as<int>();
    int gy=a.n[1]>1?2:0, gz=a.n[2]>1?2:0;
    for (int k=-gz;k<a.n[2]+gz;++k) for (int j=-gy;j<a.n[1]+gy;++j)
      for (int i=-2;i<a.n[0]+2;++i) {
        int x[]={i,j,k}, dir=-1, code=0;
        for (int d=0;d<3;++d) if (x[d]<0 || x[d]>=a.n[d]) {
          if (dir>=0) {dir=3;break;}
          dir=d;
        }
        if (dir<0) {
          require(g.flags[g.index(i,j,k)]==0,"compressible mode requires a full fluid box");
        } else if (dir==3) {
          map[at(i,j,k)]=at(0,0,0); continue;
        } else {
          int d=dir,n=a.n[d],q=x[d];
          x[d]=q<0?-1:n;
          int type=g.flags[g.index(x[0],x[1],x[2])]&15;
          if (g.periodic[d]) x[d]=(q+n)%n;
          else if (type==1 || type==2) {
            x[d]=q<0?-1-q:2*n-1-q;
            code=d+1;
          } else {
            require(type==3 || type==4,"compressible boundary must be wall, slip, open, outflow or periodic");
            x[d]=q<0?0:n-1;
          }
        }
        int source=at(x[0],x[1],x[2]);
        map[at(i,j,k)]=code?-3*source-code:source;
      }
  }
  static Report fresh() {
    Report r{};
    r.alpha_min=1;
    r.min_m1=r.min_m2=r.min_p=r.min_c2=std::numeric_limits<double>::infinity();
    return r;
  }
  // In a stiffened gas a tentative Euler state can have a real sound
  // speed yet negative absolute pressure. Redistribute over internal faces
  // of the affected patch, before SSP blending. Uniform cell volumes are
  // essential. Only the double backend accepts a stiffened material.
  bool redistribute(Buffer y,bool blend,Report& s,int& passes) {
    if constexpr (!std::is_same_v<T,double>) return false;
    else {
      double* q=y.as<double>();
      double* tag=prim.as<double>(); // primitive scratch is dead
      const double* q0=initial.as<double>();
      const int* map=mapping.as<int>();
      bool passed=true;
      std::vector<int> bad,patch;
      interior([&](int c,size_t) {
        auto w=fp64::load7(a,q,c);
        double p=-1,c2=-1;
        passed &= fp64::state_test(a,w,p,c2);
        tag[c]=0;
        if (p<=0) bad.push_back(c);
      });
      if (!passed) return false;
      auto margin=[&](fp64::Flow7 w) {
        return w.v[5]-fp64::eos_b(a,w.v[6])-fp64::kinetic7(w,1./(w.v[0]+w.v[1]));
      };
      for (int cell:bad) {
        auto start=fp64::load7(a,q,cell);
        double worst=margin(start);
        if (worst>0) continue;
        patch.clear(); patch.push_back(cell); tag[cell]=1;
        fp64::Flow7 sum=start,mean{};
        double center=0;
        size_t front=0;
        // Grow in face-connected rings. Periodic partners are physical
        // neighbors. Reflections and extrapolations cannot supply donors.
        for(int radius=1;radius<=12;++radius) {
          const size_t n=patch.size();
          for(;front<n;++front) for(int d=0;d<3;++d) if(a.n[d]>1)
            for(int side:{-1,1}) {
              int h=map[patch[front]+side*a.i[d]];
              if (h<0 || tag[h]!=0) continue;
              tag[h]=1; patch.push_back(h);
              auto w=fp64::load7(a,q,h);
              worst=std::min(worst,margin(w));
              for(int m=0;m<7;++m) sum.v[m]+=w.v[m];
            }
          for(int m=0;m<7;++m) mean.v[m]=sum.v[m]/double(patch.size());
          center=margin(mean);
          if (center>0 || n==patch.size()) break;
        }
        if (!(center>0)) return false;
        // E-K-B(alpha) is concave. The same convex weight for all slots
        // and all members guarantees a positive margin in exact arithmetic.
        // Equal and opposite pair exchanges cancel over the patch.
        const double theta=(.5*center-worst)/(center-worst);
        for(int c:patch) {
          for(int m=0;m<7;++m)
            q[c+m*stride]+=theta*(mean.v[m]-q[c+m*stride]);
          tag[c]=0;
        }
        ++passes;
      }
      s=fresh();
      bool valid=true;
      interior([&](int c,size_t) {
        for(int phase=0;phase<=int(blend);++phase) {
          if (phase) for(int m=0;m<7;++m)
            q[c+m*stride]=.5*(q[c+m*stride]+q0[c+m*stride]);
          auto w=fp64::load7(a,q,c);
          double p=-1,c2=-1;
          valid &= fp64::state_test(a,w,p,c2) && p>0;
          s.alpha_min=std::min(s.alpha_min,w.v[6]); s.alpha_max=std::max(s.alpha_max,w.v[6]);
          s.min_m1=std::min(s.min_m1,w.v[0]); s.min_m2=std::min(s.min_m2,w.v[1]);
          s.min_p=std::min(s.min_p,p); s.min_c2=std::min(s.min_c2,c2);
        }
      });
      return valid;
    }
  }
  bool stage(Buffer q,Buffer y,bool blend,Report& r,double weight) {
    a.i[6]=blend;
    dev->run("shock_primitive",a,{q,mapping,prim},ext[0],ext[1],ext[2]);
    for (int d=0;d<3;++d) if (a.n[d]>1) {
      a.i[4]=d;
      dev->run("shock_flux",a,{prim,flux[d]},a.n[0]+(d==0),a.n[1]+(d==1),a.n[2]+(d==2));
    }
    dev->run("shock_update",a,{q,initial,flux[0],flux[1],flux[2],y,test},a.n[0],a.n[1],a.n[2]);
    dev->run("shock_report",a,{test,flux[0],flux[1],flux[2],out},a.i[7],a.n[1],a.n[2]);
    dev->wait();
    double vmax[3]{}, budget[6]{};
    bool passed=true;
    Report s=fresh();
    for (int line=0;line<rows;++line) {
      const T* v=out.as<T>()+HROWS*line;
      s.alpha_min=std::min(s.alpha_min,double(v[0]));
      s.alpha_max=std::max(s.alpha_max,double(v[1]));
      s.min_m1=std::min(s.min_m1,double(v[2]));
      s.min_m2=std::min(s.min_m2,double(v[3]));
      s.min_p=std::min(s.min_p,double(v[4]));
      s.min_c2=std::min(s.min_c2,double(v[5]));
      for (int d=0;d<3;++d) vmax[d]=std::max(vmax[d],double(v[6+d]));
      for (int m=0;m<6;++m) budget[m]+=v[9+m];
      passed &= v[15]==0 && std::isfinite(v[4]) && v[5]>0;
    }
    if (passed && s.min_p<=0 && repair) {
      if (blend) { // recover the unblended Euler state for face corrections
        a.i[6]=0;
        dev->run("shock_update",a,{q,initial,flux[0],flux[1],flux[2],y,test},a.n[0],a.n[1],a.n[2]);
        dev->wait();
      }
      passed=redistribute(y,blend,s,r.repairs);
    }
    r.alpha_min=std::min(r.alpha_min,s.alpha_min);
    r.alpha_max=std::max(r.alpha_max,s.alpha_max);
    r.min_m1=std::min(r.min_m1,s.min_m1); r.min_m2=std::min(r.min_m2,s.min_m2);
    r.min_p=std::min(r.min_p,s.min_p); r.min_c2=std::min(r.min_c2,s.min_c2);
    double bound=0;
    for (int d=0;d<3;++d) bound+=vmax[d]*a.r[4+d];
    r.rate=std::max(r.rate,bound);
    for (int m=0;m<6;++m) {
      r.influx[m]+=weight*double(a.r[7])*budget[m];
      passed &= std::isfinite(budget[m]);
    }
    return passed && bound>0 && std::isfinite(bound);
  }
public:
  Solver(const Config& cfg,std::unique_ptr<Device<T>> d):
      dev(std::move(d)),order(cfg.order),padded(cfg.grid.size()),cfl(cfg.cfl),repair(cfg.pressure_repair) {
    const Setup& g=cfg.grid;
    require(order==1 || order==2,"HLLC order must be 1 or 2");
    require(cfl>0 && cfl<=.5,"HLLC CFL must be in (0,0.5]");
    require(!g.axisymmetric,"HLLC requires Cartesian coordinates");
    require(g.n(0)>1 && g.n(1)>0 && g.n(2)>0 && g.flags.size()==padded,"invalid HLLC box");
    require(padded<=size_t(std::numeric_limits<int>::max()/9),"HLLC grid too large");
    double h[3]{};
    for (int i=0;i<3;++i) {
      int n=a.n[i]=g.n(i);
      ext[i]=n+(n>1?4:0);
      h[i]=uniform_width(g,i);
      require(h[i]>0 && std::isfinite(h[i]),"invalid spacing");
      for (int j=0;j<n;++j) {
        double step=g.lines[i][j+1]-g.lines[i][j];
        require(std::abs(step/h[i]-1)<1e-9,"HLLC requires uniform spacing per direction");
      }
      a.r[4+i]=T(1/h[i]);
      if (g.periodic[i]) a.i[8]|=1<<i;
    }
    for (int i=0;i<3;++i) a.r[i+8]=T(h[(i+1)%3]*h[(i+2)%3]);
    set_eos(a,cfg.eos);
    a.i[0]=1; a.i[1]=ext[0]; a.i[2]=ext[0]*ext[1];
    stride=a.i[3]=a.i[2]*ext[2];
    a.i[7]=(a.n[0]+HCHUNK-1)/HCHUNK;
    rows=a.i[7]*a.n[1]*a.n[2];
    mapping=dev->ints(stride); build_map(g);
    initial=dev->reals(7*stride); mid=dev->reals(7*stride); next=dev->reals(7*stride);
    prim=dev->reals(8*stride);
    for (int n=0;n<3;++n) flux[n]=a.n[n]>1?dev->reals(9*stride):flux[0];
    test=dev->reals(6*stride);
    out=dev->reals(HROWS*rows);
  }
  void initialize(const Fields& v,double previous_rate) override {
    dev->wait(); rate=0;
    for (const auto& field:v) require(field.size()==padded,"HLLC input size mismatch");
    T* data=initial.as<T>(); double vmax[3]{};
    interior([&](int c,size_t k) {
      auto q=initial_cell(a,v,k,vmax);
      for (int m=0;m<7;++m) data[c+m*stride]=q.v[m];
    });
    for (int d=0;d<3;++d) rate+=vmax[d]*a.r[4+d];
    if (previous_rate>0) rate=previous_rate;
    require(rate>0 && std::isfinite(rate),"invalid initial HLLC wave bound");
  }
  void download(Fields& v) override {
    require(rate>0,"initialize the HLLC solver first");
    dev->wait();
    for (auto& field:v) field.assign(padded,0.);
    const T* data=initial.as<T>();
    interior([&](int c,size_t k) {
      for (int m=0;m<7;++m) v[m][k]=data[c+m*stride];
    });
  }
  Report step(double ceiling) override {
    require(rate>0,"initialize the HLLC solver first");
    require(ceiling>0,"positive time-step ceiling required");
    double dt=std::min(ceiling,.99*cfl/rate);
    bool low=order==1;
    const int attempts=20;
    for (int attempt=0;attempt<attempts;++attempt) {
      require(T(dt)>0,"HLLC time-step underflow");
      Report r=fresh();
      r.dt=dt; r.retries=attempt; r.first_order=low;
      a.i[5]=low?1:2; a.r[7]=T(dt);
      bool ok=stage(initial,mid,false,r,low?1.:.5);
      if (ok && !low) ok=stage(mid,next,true,r,.5);
      if (!ok && attempt+1==attempts) {
        std::ostringstream why;
        why<<"HLLC rejected "<<attempts<<" attempts at dt="<<dt
           <<", alpha=["<<r.alpha_min<<","<<r.alpha_max<<"]"
           <<", min partial masses="<<r.min_m1<<","<<r.min_m2
           <<", min p="<<r.min_p<<", min c^2="<<r.min_c2
           <<" (-1 marks an invalid state). Check the wave bounds and input.";
        throw std::runtime_error(why.str());
      }
      if (!ok) {
        if (low) dt*=.5;
        low=true;
        continue;
      }
      if (std::max(double(a.r[7]),dt)*r.rate>cfl) {
        dt=.97*cfl/r.rate;
        continue;
      }
      std::swap(initial,low?mid:next);
      rate=r.rate;
      return r;
    }
    throw std::runtime_error("HLLC failed to satisfy the CFL bound in 20 attempts");
  }
};
} // namespace
void check_initial(const Setup& g,const std::array<EOS,2>& eos,const Fields& v) {
  for (const auto& field:v) require(field.size()==g.size(),"HLLC input size mismatch");
  auto check=[&](auto a) {
    set_eos(a,eos);
    for (int d=0;d<3;++d) a.n[d]=g.n(d);
    for (int k=0;k<g.n(2);++k) for (int j=0;j<g.n(1);++j) for (int i=0;i<g.n(0);++i)
      initial_cell(a,v,g.index(i,j,k));
  };
  if (g.single || g.gpu) check(ArgsOf<float>{}); else check(ArgsOf<double>{});
}
std::unique_ptr<Integrator> make_integrator(const Config& cfg) {
  if (!cfg.grid.single && !cfg.grid.gpu)
    return std::make_unique<Solver<double>>(cfg,std::make_unique<CpuDevice<double>>(fp64::table()));
  require(cfg.eos[0].pinf==0 && cfg.eos[1].pinf==0,"stiffened liquids require CPU double precision");
  std::unique_ptr<Device<float>> backend;
  if (cfg.grid.gpu) {
#ifdef __APPLE__
    static constexpr char source[] =
#include "shock_metal.inc"
    ;
    backend=std::make_unique<GpuDevice>(source);
#else
    throw std::runtime_error("Metal requires an Apple GPU");
#endif
  } else backend=std::make_unique<CpuDevice<float>>(fp32::table());
  return std::make_unique<Solver<float>>(cfg,std::move(backend));
}
} // namespace solar::shock
