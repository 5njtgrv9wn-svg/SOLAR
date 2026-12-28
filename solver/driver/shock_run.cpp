// Time control and conservation accounting for the hyperbolic mode.
#include "output.h"
#include "shock_problem.h"
#include <cmath>
#include <iostream>
#include <limits>
#include <iomanip>

namespace solar::shock {
namespace {
using Clock=std::chrono::steady_clock;
constexpr auto infinity=std::numeric_limits<double>::infinity();
constexpr auto epsilon=std::numeric_limits<double>::epsilon();
constexpr std::array<const char*,6> names{"mass1","mass2","momentum_x","momentum_y","momentum_z","energy"};

void configuration(std::ostream& f,const Problem& r) {
  const auto& c=r.c;
  const auto& s=c.setup;
  f << std::setprecision(17)
    << "  \"name\":" << quote(c.name) << ",\"mode\":\"compressible\",\"order\":" << r.order << ",\"cfl\":" << c.cfl
    << ",\"device\":\"" << (s.gpu?"gpu":"cpu") << "\",\"precision\":\"" << (s.single?"single":"double") << "\",\n"
    << "  \"geometry\":" << quote(c.geometry) << ",\"level\":" << quote(c.level)
    << ",\"cells\":" << c.count << ",\"blocks\":" << c.blocks << ",\"shape\":[" << s.n(0) << ',' << s.n(1) << ',' << s.n(2) << "],\n"
    << "  \"fluids\":[";
  for(int i=0;i<2;++i) {
    f << (i?",":"") << "{\"id\":" << quote(c.fluids[i]) << ",\"gamma\":" << r.eos[i].gamma
      << ",\"p_inf\":" << r.eos[i].pinf << ",\"source\":\"" << (r.explicit_eos[i]?"case":"database") << "\"}";
  }
  f << "]";
  if(r.line_interval>0)
    f << ",\"centerline_jk\":[" << r.line_jk[0] << ',' << r.line_jk[1] << "],\"centerline_every\":" << r.line_interval;
}

struct Record {
  const Problem& r;
  const Case& c;
  const Setup& s;
  fs::path out;
  Clock::time_point start=Clock::now();
  double elapsed=0;
  int steps=0,frames=0,lines=0,retries=0,repairs=0,low=0;
  double t=0,dt=0,courant=0,peak_cfl=0,amin=1,amax=0,min1=infinity,min2=infinity,minp=infinity,minc2=infinity;
  std::ofstream history,probes,axis;
  Seven initial{},inflow{},balance{},peak{};
  Record(const Problem& problem,const fs::path& folder):r(problem),c(r.c),s(c.setup),out(folder) {
    prepare_directory(c,out);
    history=stream(out/"history.csv"); probes=stream(out/"probes.csv");
    history << "step,time,dt,cfl,retries,repair_patches,first_order_steps,alpha_min,alpha_max,min_m1,min_m2,min_pressure,min_sound_speed_sq,max_speed";
    for(auto var:names) history << ',' << var << ",inflow_" << var << ",balance_" << var;
    history << '\n';
    probes << "step,time,probe,x,y,z,alpha1,u,v,w,p,m1,m2,E\n";
    if(r.line_interval>0) {axis=stream(out/"centerline.csv"); axis << "time,i,p,alpha1\n";}
  }
  double seconds() const {return elapsed+std::chrono::duration<double>(Clock::now()-start).count();}
  void update(const Report& b,double time) {
    ++steps; dt=b.dt; t=time; retries+=b.retries; repairs+=b.repairs; low+=b.first_order;
    for(int v=0;v<6;++v) inflow[v]+=b.influx[v];
    courant=b.rate*dt; peak_cfl=std::max(peak_cfl,courant);
    min1=std::min(min1,b.min_m1); min2=std::min(min2,b.min_m2);
    minp=std::min(minp,b.min_p); minc2=std::min(minc2,b.min_c2);
    amin=std::min(amin,b.alpha_min); amax=std::max(amax,b.alpha_max);
  }
  void observe(const Fields& q) {
    double speed=0,lo=1,hi=0,m1=infinity,m2=infinity,pmin=infinity,c2min=infinity;
    Seven total{},err{};
    const double cell_volume=uniform_width(s,0)*uniform_width(s,2)*uniform_width(s,1);
    cells(s,[&](int,int,int,size_t n) {
      auto a=q[ALPHA][n],rho=q[M1][n]+q[M2][n],p=r.pressure(q,n);
      auto [A,B]=r.coefficients(a);
      double c2=((1+A)*p+B)/(rho*A);
      if(!(p>0 && c2>0 && std::isfinite(c2))) throw std::runtime_error("invalid pressure or wave speed");
      lo=std::min(lo,a); hi=std::max(hi,a); m1=std::min(m1,q[M1][n]); m2=std::min(m2,q[M2][n]);
      pmin=std::min(pmin,p); c2min=std::min(c2min,c2);
      double mag=0;
      for(int d=0;d<3;++d) mag+=q[MX+d][n]*q[MX+d][n];
      speed=std::max(speed,mag/(rho*rho));
      for(int v=0;v<6;++v) {
        double y=q[v][n]-err[v],next=total[v]+y;
        err[v]=(next-total[v])-y; total[v]=next;
      }
    });
    amin=std::min(amin,lo); amax=std::max(amax,hi); min1=std::min(min1,m1); min2=std::min(min2,m2);
    minp=std::min(minp,pmin); minc2=std::min(minc2,c2min);
    history << steps << ',' << t << ',' << dt << ',' << courant << ',' << retries << ',' << repairs << ',' << low
            << ',' << lo << ',' << hi << ',' << m1 << ',' << m2 << ',' << pmin << ',' << c2min << ',' << std::sqrt(speed);
    for(int v=0;v<6;++v) {
      double value=total[v]*cell_volume;
      if(steps==0) initial[v]=value;
      balance[v]=value-initial[v]-inflow[v];
      peak[v]=std::max(peak[v],std::abs(balance[v]));
      history << ',' << value << ',' << inflow[v] << ',' << balance[v];
    }
    history << '\n';
    for(size_t h=0;h<c.probes.size();++h) {
      auto& p=c.probes[h];
      auto n=s.index(p.ijk[0],p.ijk[1],p.ijk[2]);
      double rho=q[M1][n]+q[M2][n];
      probes << steps << ',' << t << ',' << h << ',' << p.xyz[0] << ',' << p.xyz[1] << ',' << p.xyz[2] << ',' << q[ALPHA][n];
      for(int d=0;d<3;++d) probes << ',' << q[MX+d][n]/rho;
      probes << ',' << r.pressure(q,n) << ',' << q[M1][n] << ',' << q[M2][n] << ',' << q[ENERGY][n] << '\n';
    }
  }
  void centerline(const Fields& q) {
    if(!axis.is_open()) return;
    for(int i=0;i<s.n(0);++i) {
      auto n=s.index(i,r.line_jk[0],r.line_jk[1]);
      axis << t << ',' << i << ',' << r.pressure(q,n) << ',' << q[ALPHA][n] << '\n';
    }
    ++lines;
  }
  void status(const std::string& state,const std::string& detail="") const {
    auto f=stream(out/"status.tmp");
    f << "{\n  \"status\":" << quote(state) << ",\"detail\":" << quote(detail) << ",\n";
    configuration(f,r);
    f << ",\n  \"time\":" << t << ",\"steps\":" << steps << ",\"frames\":" << frames << ",\"wall_seconds\":" << seconds()
      << ",\"retries\":" << retries << ",\"repair_patches\":" << repairs << ",\"first_order_steps\":" << low << ",\"peak_cfl\":" << peak_cfl
      << ",\n  \"alpha_min\":" << amin << ",\"alpha_max\":" << amax;
    if(std::isfinite(minc2))
      f << ",\"min_m1\":" << min1 << ",\"min_m2\":" << min2 << ",\"min_pressure\":" << minp << ",\"min_sound_speed_sq\":" << minc2;
    f << ",\n  \"budgets\":{\n";
    for(int v=0;v<6;++v)
      f << "    " << quote(names[v]) << ":{\"initial\":" << initial[v] << ",\"inflow\":" << inflow[v]
        << ",\"balance\":" << balance[v] << ",\"max_abs_balance\":" << peak[v] << "}" << (v==5?"\n":",\n");
    f << "  }\n}\n";
    f.close(); fs::rename(out/"status.tmp",out/"status.json");
  }
  void frame(const Fields& q) {
    history.flush(); probes.flush(); if(axis.is_open()) axis.flush();
    snapshot(c,out,frames,steps,t,[&](int d,size_t n) {
      auto rho=q[M1][n]+q[M2][n];
      if(d<2) return d==0?q[ALPHA][n]:1.-q[ALPHA][n];
      if(d<5) return q[MX+d-2][n]/rho;
      if(d==5) return r.pressure(q,n);
      if(d==6) return 1.;
      if(d<9) return q[d-7][n];
      return d==9?q[ENERGY][n]:rho;
    },true);
    ++frames; status("running");
    std::cout << "step " << steps << "  t " << t << "  CFL " << courant << "  min p " << minp
              << "  retries " << retries << "  " << seconds() << " s" << std::endl;
  }
  void line_solution(const Fields& q) const {
    if(s.n(1)!=1 || s.n(2)!=1) return;
    auto f=stream(out/"solution.csv");
    f << "x,m1,m2,momentum,energy,alpha,rho,u,p\n";
    for(int i=0;i<s.n(0);++i) {
      size_t n=s.index(i,0,0);
      double rho=q[M1][n]+q[M2][n];
      f << centre(s,0,i) << ',' << q[M1][n] << ',' << q[M2][n] << ',' << q[MX][n] << ',' << q[ENERGY][n]
        << ',' << q[ALPHA][n] << ',' << rho << ',' << q[MX][n]/rho << ',' << r.pressure(q,n) << '\n';
    }
    f.close();
  }
};

void solve(Problem& p,Record& r,const Recovery& options) {
  auto& c=p.c;
  auto solver=make_integrator(Config{c.setup,p.eos,c.cfl,p.order});
  auto q=p.initial();
  double rate=0;
  OutputChecks archive;
  auto checkpoint=[&](const fs::path& from) {
    std::ostringstream settings;
    configuration(settings,p);
    Checkpoint file(c,r.out,from,settings.str());
    double elapsed=r.seconds();
    file.state(r.steps,r.frames,r.t,r.dt,elapsed,rate,r.lines,r.retries,r.repairs,r.low,
               r.courant,r.peak_cfl,r.amin,r.amax,r.min1,r.min2,r.minp,r.minc2,
               r.initial,r.inflow,r.balance,r.peak);
    for (auto& field:q) file.state(field);
    file.log("history.csv",r.history); file.log("probes.csv",r.probes);
    if (r.axis.is_open()) file.log("centerline.csv",r.axis);
    file.finish(c,r.frames,r.steps,r.t,11,archive);
    if (!from.empty()) r.elapsed=elapsed;
  };
  if (!options.from.empty()) {
    checkpoint(options.from);
    require(options.pause<0 || options.pause>=r.frames,"pause index precedes the next output");
  }
  solver->initialize(q,rate);
  if (options.from.empty()) {
    solver->download(q);
    r.observe(q); r.centerline(q); r.frame(q);
  } else r.status("running");
  if (options.save) checkpoint({});
  while(r.t<c.t_end) {
    if (options.paused(r.frames,r.t,c.t_end)) { r.status("paused"); return; }
    require(r.steps<c.max_steps,"max_steps reached before t_end");
    double next_frame=std::min(c.t_end,r.frames*c.interval);
    double next_axis=p.line_interval>0?std::min(c.t_end,r.lines*p.line_interval):infinity;
    double goal=std::min(next_frame,next_axis);
    if(c.t_end-goal<=32*epsilon*c.t_end) goal=c.t_end;
    double cap=std::min(goal-r.t,c.dt_cap);
    require(cap>0 && r.t+cap>r.t,"step below machine resolution");
    Report b=solver->step(cap);
    require(b.dt>0 && b.dt<=cap*(1.+1.e-12) && b.dt+r.t>r.t,"invalid CFL step");
    double t=r.t+b.dt;
    if(goal-t<=32*epsilon*goal) t=goal;
    r.update(b,t);
    rate=b.rate;
    require(b.min_p>0 && b.min_c2>0,"nonpositive pressure or squared sound speed in an accepted stage");
    bool frame=next_frame-t<=32*epsilon*t, line=next_axis-t<=32*epsilon*t;
    bool sample=frame || r.steps%c.history_every==0;
    if(sample || line) {
      solver->download(q);
      if(sample) r.observe(q);
      if(line) r.centerline(q);
      if(frame) {
        r.frame(q);
        if (options.save && t<c.t_end) checkpoint({});
      }
    }
  }
  r.line_solution(q);
  r.status("complete");
  // Retain the last resumable state until all final output has closed.
  if (options.save) checkpoint({});
}
} // namespace
int run_shock(const fs::path& input,const fs::path& grid,const fs::path& db,const fs::path& out,
              bool gpu,bool single,bool check,const Recovery& recovery) {
  auto p=problem(input,grid,db,gpu,single);
  if(check) {
    auto q=p.initial();
    check_initial(p.c.setup,p.eos,q);
    std::cout << "{\n"; configuration(std::cout,p); std::cout << "\n}\n";
    return 0;
  }
  std::cout << "SOLAR  " << p.c.name << "  HLLC  " << p.c.count << " cells  " << p.c.blocks << " blocks  "
            << (gpu?"Metal":"CPU") << (single?" single":" double") << std::endl;
  Record r(p,out);
  try {solve(p,r,recovery);}
  catch(const std::exception& e) {r.status("failed",e.what()); throw;}
  return 0;
}
} // namespace solar::shock
