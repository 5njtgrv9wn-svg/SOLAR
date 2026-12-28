// MAC finite-volume controller. The host builds the geometry and schedules
// kernels, including the linear solvers. Cell fields stay resident on the device.
#include "../driver/contract.h"
#include "backend.h"
#include "sweeps.h"
#include <numbers>
#include <numeric>

namespace solar {
namespace {
using Triple = std::array<Buffer, 3>;
using Buffers = std::initializer_list<Buffer>;

template<class T>
class LowSpeed final : public Stepper {
  using Args = ArgsOf<T>;
  struct Level {
    Args g;
    Triple a;
    Buffer diag, f, x, tmp;
    bool jacobi = false;
  };
  std::unique_ptr<Device<T>> device;
  Args a;
  std::vector<int> dirs;
  int size, rows, fluid = 0, counter = 0, ng[2]{};
  bool viscous, anchored = false, initialized = false, cached_velocity = false;
  bool startup_projection, first_step = true;
  double volume_scale, tol;
  std::vector<Level> levels;
  Buffer fl, pv, geo, law[2], C, Cwork[2], p, rho, mu, shear, delta, summary;
  Buffer F, M, m0, m1, dil;
  Triple u, work[2];
  // Direction, matrix product, residual, preconditioned residual and diagonal.
  // The pressure solve borrows component 0 of these scratch arrays.
  Triple direction, product, residual, z, diag;

  void run(const char* k, const Args& b, Buffers v, int face = -1) {
    device->run(k, b, v, b.n[0] + (face == 0), b.n[1] + (face == 1), b.n[2] + (face == 2));
  }
  void all_faces(const char* k, int d, Buffers v) {
    Args b = a; b.i[6] = d;
    device->run(k, b, v, a.n[0] + 1, a.n[1] + 1, a.n[2] + 1);
  }
  void ghosts(Buffer x, int e) {
    Args b = a; b.i[7] = e;
    // Update physical boundaries before copying their transverse periodic images.
    for (int copy = (e == 4); copy <= 1; ++copy)
      for (int d : dirs) if (a.i[d] == copy) {
        b.i[6] = d;
        device->run("ghosts", b, {x, fl, pv}, a.n[d == 0 ? 1 : 0] + 6, a.n[d == 2 ? 1 : 2] + 6, 6);
      }
  }
  void upload(Buffer x, const Field& v) {
    if (v.size() != size_t(size)) throw std::invalid_argument("field size does not match padded grid");
    std::copy(v.begin(), v.end(), x.as<T>());
  }
  void read(Buffer x, Field& v) {
    v.assign(x.as<T>(), x.as<T>() + size);
  }
  void zero(Buffer x, bool halo = false) {
    Args b = a; b.r[0] = 0;
    if (halo) device->run("set_all", b, {x}, size);
    else run("set", b, {x});
  }
  void combine(const char* k, Buffer x, Buffer y, double scale) {
    Args b = a; b.r[0] = T(scale); run(k, b, {x,y});
  }
  void dot(Buffer x, Buffer y, int slot) {
    Args b = a; b.i[6] = rows * slot;
    device->run("dot_rows", b, {x,y,summary}, a.n[1], a.n[2]);
  }
  double sum(int slot) const {
    const T* first = summary.as<T>() + rows * slot;
    return std::accumulate(first, first + rows, 0.);
  }
  void remove_mean(Buffer x) {
    if (anchored) return;
    Args b = a; b.i[6] = 0;
    device->run("sum_rows", b, {x,summary}, a.n[1], a.n[2]);
    device->wait();
    b.r[0] = T(-sum(0) / fluid);
    run("shift_fluid", b, {x,fl});
  }
  void pressure_gauge() {
    if (anchored) return;
    // Keep small pressure differences resolvable in the light phase. Shift
    // only the pressure history, never the increment used in correct().
    Buffer weight = levels[0].diag;
    dot(p,weight,0);
    Args b = a; b.i[6] = rows;
    device->run("sum_rows",b,{weight,summary},a.n[1],a.n[2]);
    device->wait();
    double total = sum(1);
    if (total > 0) {
      b.r[0] = T(-sum(0)/total);
      run("shift_fluid",b,{p,fl});
    }
  }
  void hierarchy() {
    Args b = a;
    while (true) {
      int count = (b.n[0]+6)*(b.n[1]+6)*(b.n[2]+6);
      Level l{}; l.g = b;
      for (int d = 0; d < 3; ++d) {
        l.a[d] = device->reals(count);
        if (b.i[d] && (b.n[d] & 1) && b.n[d] > 1) l.jacobi = true;
      }
      l.diag = device->reals(count); l.tmp = device->reals(count);
      l.x = device->reals(count); l.f = device->reals(count);
      levels.push_back(l);
      bool reduced = false;
      for (int d = 0; d < 3; ++d) {
        bool half = b.n[d] > 3 && b.n[d] % 2 == 0;
        b.i[6+d] = half ? 2 : 1;
        b.n[d] /= b.i[6+d];
        reduced |= half;
      }
      if (!reduced) break;
    }
  }
  void coefficients() {
    for (size_t j = 0; j < levels.size(); ++j) {
      auto& l = levels[j];
      for (int d : dirs) {
        if (j == 0) {
          all_faces("pressure_coef", d, {l.a[d],fl,geo,rho});
        } else {
          Args b = l.g; b.i[5] = d;
          run("mg_coarse_coef", b, {levels[j-1].a[d], l.a[d]}, d);
        }
      }
      run("mg_diag", l.g, {l.a[0],l.a[1],l.a[2],l.diag});
    }
  }
  void smooth(Level& l, int count, bool reverse) {
    Args b = l.g;
    for (int i = 0; i < 2*count; ++i) {
      if (l.jacobi) {
        run("mg_jacobi", b, {l.x,l.f,l.a[0],l.a[1],l.a[2],l.diag,l.tmp});
        std::swap(l.x, l.tmp);
      } else {
        b.i[6] = (i & 1) ^ int(reverse);
        device->run("mg_smooth", b, {l.x,l.f,l.a[0],l.a[1],l.a[2],l.diag},
                    (b.n[0]+1)/2,b.n[1],b.n[2]);
      }
    }
  }
  void cycle(size_t j) {
    auto& l = levels[j];
    bool last = j+1 == levels.size();
    int count = last ? 4 : 1;
    smooth(l, count, false);
    if (!last) {
      auto& coarse = levels[j+1];
      run("mg_residual", l.g, {l.x,l.f,l.a[0],l.a[1],l.a[2],l.tmp});
      run("mg_restrict", coarse.g, {l.tmp,coarse.f,coarse.x});
      cycle(j+1);
      device->run("mg_prolong", coarse.g, {coarse.x,l.x},l.g.n[0],l.g.n[1],l.g.n[2]);
    }
    smooth(l, count, true);
  }
  void stress(const Triple& x, const Triple& rhs, Triple& target, int mode) {
    for (int d : dirs) ghosts(x[d], 4);
    for (int d : dirs) {
      Args b = a; b.i[6] = d; b.i[8] = mode;
      run("viscous", b, {x[0],x[1],x[2],rhs[d],target[d],fl,geo,rho,mu,pv});
    }
  }

  // Both operators are symmetric in integral units. The pressure V-cycle
  // pairs pre/post colour order and uses transpose restriction/prolongation.
  template<bool pressure>
  void solve(Triple& x, const Triple& rhs, double& error, int& steps, double target=0) {
    if (target==0) target=tol;
    auto& fine = levels.front();
    const int nc = pressure ? 1 : int(dirs.size());
    auto each = [&](auto op) { for (int j=0; j<nc; ++j) op(dirs[j]); };
    auto dots = [&](const Triple& y, const Triple& v, int slot) {
      each([&](int d) { dot(y[d],v[d],slot+d); });
    };
    auto reduce = [&](int slot) {
      double value = 0;
      each([&](int d) { value += sum(slot+d); });
      if (!std::isfinite(value)) throw std::runtime_error("non-finite linear solver reduction");
      return value;
    };
    auto true_residual = [&]() {
      if constexpr (pressure)
        run("mg_residual", a, {x[0],rhs[0],fine.a[0],fine.a[1],fine.a[2],residual[0]});
      else stress(x,rhs,residual,1);
      dots(residual,residual,0);
    };
    if constexpr (pressure) {
      zero(x[0],true);
      run("copy",a,{rhs[0],residual[0]});
      dots(residual,residual,0);
    } else {
      stress(x,rhs,diag,2);
      stress(x,rhs,product,3);       // scale by the physical right hand side
      dots(product,product,3);
      true_residual();
    }
    device->wait();
    double rr = reduce(0), reference = pressure ? rr : std::max(rr,reduce(3));
    if (rr == 0) return;
    error = std::sqrt(rr / reference);
    if (error <= target) return;

    each([&](int d) { zero(direction[d], true); });
    const int limit = pressure ? 150 : 400;
    double previous = 0;
    int restarts = 0;
    while (steps < limit) {
      if constexpr (pressure) {
        std::swap(fine.f,residual[0]);
        std::swap(fine.x,z[0]);
        zero(fine.x,true);
        cycle(0);
        std::swap(fine.f,residual[0]);
        std::swap(fine.x,z[0]);
      } else each([&](int d) { run("divide",a,{residual[d],diag[d],z[d]}); });
      dots(residual,z,0);
      if (previous > 0) dots(residual,residual,3);
      device->wait();
      double rz = reduce(0);
      if (previous > 0) rr = reduce(3);
      if (rr <= target*target*reference || rz <= 0) {
        true_residual(); device->wait();
        rr = reduce(0); error = std::sqrt(rr/reference);
        if (error <= target || ++restarts > 2 || rz <= 0) return;
        previous = 0;
        continue;
      }
      double beta = previous > 0 ? rz/previous : 0;
      each([&](int d) { combine("xpay",direction[d],z[d],beta); });
      if constexpr (pressure)
        run("mg_apply",a,{direction[0],fine.a[0],fine.a[1],fine.a[2],product[0]});
      else stress(direction,rhs,product,0);
      dots(direction,product,0); device->wait();
      double denom = reduce(0);
      if (denom <= 0) break;
      double alpha = rz/denom;
      each([&](int d) {
        combine("axpy",x[d],direction[d],alpha);
        combine("axpy",residual[d],product[d],-alpha);
      });
      ++steps; previous = rz;
    }
    true_residual(); device->wait();
    error = std::sqrt(reduce(0)/reference);
  }
  // A tall hydrostatic column can have pressure differences close to the
  // rounding resolution of the increment. A second solve for the defect
  // retains the small correction separately until the velocity update.
  // Read the same shared face coefficients, evaluate b-A(q+e) in double,
  // and keep the norm relative to the original right hand side.
  double pressure_defect(Buffer rhs, Buffer high, Buffer low, Buffer defect) {
    device->wait();
    const T *b=rhs.as<T>(), *q=high.as<T>(), *e=low.as<T>();
    const int *flags=fl.as<int>();
    T* r=defect.as<T>();
    const int stride[3]={1,a.n[0]+6,(a.n[0]+6)*(a.n[1]+6)};
    auto value=[&](int n) { return double(q[n])+double(e[n]); };
    double rr=0,bb=0;
    for (int k=0;k<a.n[2];++k) for (int j=0;j<a.n[1];++j) for (int i=0;i<a.n[0];++i) {
      int c=i+3+stride[1]*(j+3)+stride[2]*(k+3);
      if (flags[c]!=0) { r[c]=0; continue; }
      int pos[3]={i,j,k};
      double delta=b[c], here=value(c);
      for (int d:dirs) {
        int s=stride[d];
        const T* coeff=levels[0].a[d].template as<T>();
        int left=c-s, right=c+s;
        if (a.i[d] && pos[d]==0) left+=s*a.n[d];
        if (a.i[d] && pos[d]+1==a.n[d]) right-=s*a.n[d];
        // The exterior correction is zero on a pressure boundary. Closed
        // faces have zero conductance. Both solves start with zero halos.
        delta+=double(coeff[c])*(value(left)-here)+double(coeff[c+s])*(value(right)-here);
      }
      r[c]=T(delta);
      rr+=delta*delta; bb+=double(b[c])*b[c];
    }
    if (!std::isfinite(rr) || !std::isfinite(bb) || !(bb>0)) throw std::runtime_error("invalid pressure defect");
    return std::sqrt(rr/bb);
  }
  bool refine_pressure(Stats& stats) {
    // m0 and m1 are free after the last advection sweep.
    zero(m1,true);
    double before=pressure_defect(F,M,m1,m0);
    stats.pressure_residual=before;
    if (before<=tol) return false;
    remove_mean(m0);
    Triple correction{m1,{},{}}, defect{m0,{},{}};
    int it=0; double inner=0;
    double target=std::min(.001, .1*tol/before);
    solve<true>(correction,defect,inner,it,target);
    stats.pressure_iterations+=it;
    double after=pressure_defect(F,M,m1,m0);
    if (after>=before) return false;
    stats.pressure_residual=after;
    return true;
  }
  void project(Stats& stats) {
    coefficients();
    // Reuse VOF scratch storage after the last directional sweep.
    Triple rhs{F,{},{}}, dp{M,{},{}};
    run("divergence",a,{u[0],u[1],u[2],rhs[0],fl,geo});
    remove_mean(rhs[0]);
    solve<true>(dp,rhs,stats.pressure_residual,stats.pressure_iterations);
    stats.first_pressure_residual=stats.pressure_residual;
    if constexpr (sizeof(T)==4)
      if (stats.pressure_residual>tol) stats.pressure_refined=refine_pressure(stats);
    ghosts(dp[0],4);
    combine("axpy",p,dp[0],1);
    if (stats.pressure_refined) {
      ghosts(m1,4);
      combine("axpy",p,m1,1);
    }
    pressure_gauge();
    for (int d : dirs) {
      Args b = a; b.i[6] = d;
      run("correct",b,{u[d],dp[0],fl,geo,rho},d);
      if (stats.pressure_refined) run("correct",b,{u[d],m1,fl,geo,rho},d);
      ghosts(u[d],4);
    }
  }
  void sweep(bool transport) {
    zero(delta);
    Buffer current = C;
    Triple velocity = u;
    int last = 0;
    for (int it = 0; it < int(dirs.size()); ++it) {
      int e = dirs[sweep_index(int(dirs.size()),counter,it)];
      int to = it % 2; last = to;
      ghosts(current,3);
      Args b = a; b.i[6] = e;
      all_faces("vof_flux",e,{current,u[e],fl,geo,pv,F,M});
      run("vof_update",b,{current,C,u[e],fl,geo,F,Cwork[to],m0,m1,dil});
      run("phase_budget",b,{F,fl,delta});
      current = Cwork[to];
      if (transport) continue;
      for (Buffer x : {M,m0,m1,dil}) ghosts(x,4);
      for (int d : dirs) {
        ghosts(velocity[d],d);
        b.i[6] = d; b.i[7] = e;
        run("advect",b,{velocity[d],work[to][d],fl,M,m0,m1,dil,u[d],pv},d);
      }
      velocity = work[to];
    }
    std::swap(C,Cwork[last]);
    if (!transport) for (int d : dirs) std::swap(u[d],work[last][d]);
    counter = (counter+1) % sweep_period(int(dirs.size()));
  }
  void advance(Stats& stats) {
    // The final advection sweep wrote faces into a work buffer. Its transverse
    // periodic images must also be current for the off-diagonal strain rates.
    if (ng[0] || ng[1]) {
      for (int d : dirs) ghosts(u[d],4);
      ghosts(C,4);
    }
    Args b = a; b.i[7] = ng[0]; b.i[8] = ng[1];
    run("properties",b,{C,u[0],u[1],u[2],fl,geo,pv,law[0],law[1],rho,mu,shear});
    ghosts(rho,4); ghosts(mu,4); ghosts(p,4);
    if (a.r[8] > 0) {
      ghosts(C,3); run("vof_curvature",a,{C,fl,geo,pv,m0}); ghosts(m0,4);
    }
    for (int d : dirs) {
      b = a; b.i[6] = d;
      if (a.r[8] > 0) all_faces("vof_face",d,{C,fl,geo,m0,m1});
      run("forces",b,{u[d],fl,geo,rho,p,C,m1,pv},d);
    }
    // Hydrostatic and capillary forces can start out of balance with pressure.
    // No-slip walls would damp the tentative velocity unevenly before the
    // pressure correction sees it. Remove its gradient part before viscosity,
    // then project again after diffusion as on every subsequent step.
    Stats startup;
    if (first_step && startup_projection) project(startup);
    first_step=false;
    if (viscous) {
      for (int d : dirs) run("copy",a,{u[d],work[0][d]});
      solve<false>(u,work[0],stats.viscous_residual,stats.viscous_iterations);
    }
    project(stats);
    stats.pressure_iterations+=startup.pressure_iterations;
    stats.pressure_residual=std::max(stats.pressure_residual,startup.pressure_residual);
    stats.first_pressure_residual=std::max(stats.first_pressure_residual,startup.first_pressure_residual);
    stats.pressure_refined|=startup.pressure_refined;
  }
  void finish(Stats& stats) {
    device->run("flow_summary",a,{C,u[0],u[1],u[2],fl,geo,delta,shear,summary},a.n[1],a.n[2]);
    device->wait();
    stats.c_min = 1;
    for (int j=0;j<rows;++j) {
      const T* v = summary.as<T>() + 6*j;
      if (v[3] < 0 || !std::isfinite(v[3])) throw std::runtime_error("non-finite flow field");
      stats.c_min = std::min(stats.c_min,double(v[0]));
      stats.c_max = std::max(stats.c_max,double(v[1]));
      stats.max_divergence = std::max(stats.max_divergence,double(v[2]));
      stats.max_rate = std::max(stats.max_rate,double(v[3]));
      stats.net_volume_in += v[4] * volume_scale;
      stats.max_shear = std::max(stats.max_shear,double(v[5]));
    }
  }
  void geometry(const Setup& s) {
    const int nrow = *std::max_element(a.n,a.n+3) + 6;
    a.i[5] = nrow;
    geo = device->reals(8*nrow);
    T* table = geo.as<T>();
    for (int d=0; d<3; ++d) {
      const auto& line = s.lines[d]; int n = a.n[d];
      auto width = [&](int i) {
        if (a.i[d]) i = (i%n+n)%n;
        else i = std::clamp(i,0,n-1);
        double h = line[i+1]-line[i];
        if (!(h > 0 && std::isfinite(h))) throw std::invalid_argument("invalid grid spacing");
        return h;
      };
      for (int i=-3;i<n+3;++i) {
        double h = width(i);
        table[(2*d)*nrow+i+3] = T(h);
        table[(2*d+1)*nrow+i+3] = T((h+width(i-1))/2);
        if (d != 0) continue;
        double xl = i<0 ? line[0]+i*h : i>n ? line[n]+(i-n)*h : line[i];
        table[6*nrow+i+3] = T(s.axisymmetric ? xl+h/2 : 1);
        table[7*nrow+i+3] = T(s.axisymmetric ? xl : 1);
      }
    }
    volume_scale = s.axisymmetric ? 2*std::numbers::pi/(s.lines[1][1]-s.lines[1][0]) : 1;
  }
public:
  LowSpeed(const Setup& s, std::unique_ptr<Device<T>> backend) : device(std::move(backend)) {
    if (s.flags.size() != s.size() || s.size() > size_t(std::numeric_limits<int>::max()) ||
        s.patches.size() < 8 || s.patches.size()%8)
      throw std::invalid_argument("invalid padded grid or patch table");
    size = int(s.size());
    for (int d=0; d<3; ++d) {
      if (s.n(d)<1) throw std::invalid_argument("empty grid direction");
      a.n[d] = s.n(d); a.i[d] = s.periodic[d];
      if (d!=1 || s.n(1)>1) dirs.push_back(d);
      a.r[5+d] = T(s.gravity[d]);
    }
    a.i[3] = s.n(1)==1; a.i[4] = s.axisymmetric;
    if (s.axisymmetric && (s.n(1)!=1 || s.lines[0][0]<0 || s.periodic[0]))
      throw std::invalid_argument("axisymmetry requires x-z plane with nonnegative, nonperiodic radius");
    a.r[8] = T(s.sigma);
    tol = s.tolerance > 0 ? s.tolerance : (sizeof(T)==4 ? 2e-5 : 1e-9);
    viscous = s.uses_viscosity();
    startup_projection = s.project_at_start();
    for (int i=0; i<2; ++i) {
      if (!(s.rho[i]>0 && s.mu[i]>=0)) throw std::invalid_argument("invalid density or viscosity");
      a.r[i] = T(s.rho[i]); a.r[2+i] = T(s.mu[i]);
      const auto& v = s.shear[i];
      ng[i] = int(v.log_mu.size());
      law[i] = device->reals(ng[i]);
      std::copy(v.log_mu.begin(),v.log_mu.end(),law[i].template as<T>());
      a.r[9+2*i] = T(v.log_g0); a.r[10+2*i] = T(v.inv_dlog_g);
    }
    for (int f:s.flags) {
      if (f < 0 || size_t(f>>4) >= s.patches.size()/8) throw std::invalid_argument("invalid patch index");
    }
    for (int k=0;k<a.n[2];++k) for (int j=0;j<a.n[1];++j) for (int i=0;i<a.n[0];++i) {
      size_t c = s.index(i,j,k);
      if (s.flags[c]) continue;
      ++fluid;
      for (int d:dirs) {
        int h = d==0 ? 1 : (a.n[0]+6) * (d==1 ? 1 : (a.n[1]+6));
        for (int f:{s.flags[c-h],s.flags[c+h]}) anchored |= (f&15)==3 || (f&15)==4;
      }
    }
    if (!fluid) throw std::invalid_argument("grid has no fluid cells");
    fl = device->ints(size); pv = device->reals(s.patches.size());
    std::copy(s.flags.begin(),s.flags.end(),fl.as<int>());
    std::copy(s.patches.begin(),s.patches.end(),pv.as<T>());
    geometry(s);
    rows = a.n[1]*a.n[2];
    summary = device->reals(6*rows);
    for (Buffer* x : {&C,&Cwork[0],&Cwork[1],&p,&rho,&mu,&shear,&delta,&F,&M,&m0,&m1,&dil})
      *x = device->reals(size);
    for (Buffer& x:u) x = device->reals(size);
    for (Triple* v : {&work[0],&work[1],&direction,&product,&residual,&z,&diag})
      for (int d:dirs) (*v)[d] = device->reals(size);
    // Unused y slots still need a valid buffer binding in Metal.
    if (a.i[3]) for (Triple* v : {&work[0],&work[1],&direction,&product,&residual,&z,&diag}) (*v)[1] = u[1];
    hierarchy();
  }
  void initialize(const State& s,int completed_steps) override {
    device->wait();
    upload(C,s.c); upload(p,s.p);
    set_velocity(s.u);
    first_step = completed_steps==0;
    counter = completed_steps%sweep_period(int(dirs.size())); initialized = true;
  }
  void set_velocity(const VectorField& v) override {
    device->wait();
    cached_velocity=false;
    for (int d:dirs) {
      upload(u[d],v[d]);
      all_faces("closed_faces",d,{u[d],fl,pv}); ghosts(u[d],4);
    }
    device->wait();
  }
  void scale_transport_velocity(double scale) override {
    if (!initialized || !std::isfinite(scale)) throw std::logic_error("invalid transport velocity scale");
    // Momentum scratch is free in transport-only mode. Store the reference
    // field once. The analytic amplitude is the only time-dependent input.
    Args b=a; b.r[0]=T(scale);
    for (int d:dirs) {
      if (!cached_velocity) device->run("copy_all",a,{u[d],work[0][d]},size);
      device->run("scale_all",b,{work[0][d],u[d]},size);
    }
    cached_velocity=true;
  }
  Stats step(double dt, bool transport) override {
    if (!initialized) throw std::logic_error("initialize the stepper first");
    if (!(dt>0 && std::isfinite(dt))) throw std::invalid_argument("invalid time step");
    Stats stats;
    a.r[4] = T(dt);
    if (!transport) cached_velocity=false;
    sweep(transport);
    if (transport) zero(shear); else advance(stats);
    finish(stats);
    return stats;
  }
  void download(State& s) override {
    device->wait();
    read(C,s.c); read(p,s.p);
    for (int d=0;d<3;++d) read(u[d],s.u[d]);
  }
};
} // namespace

std::unique_ptr<Stepper> make_stepper(const Setup& s) {
  if (s.gpu || s.single) return std::make_unique<LowSpeed<float>>(s,device_float(s.gpu));
  return std::make_unique<LowSpeed<double>>(s,cpu_double());
}
} // namespace solar
