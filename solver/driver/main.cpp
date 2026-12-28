#include "output.h"
#include "shock_problem.h"
#include <cstdlib>
#include <iostream>
#include <iomanip>
#include <limits>

namespace solar {
namespace {
void help() {
  std::cout << "SOLAR  |  finite-volume, two-fluid flow\n"
    "  solar --case FILE --grid DIR --out NEWDIR [--device cpu|gpu]\n"
    "        [--precision single|double] [--database DIR] [--dry-run]\n"
    "        [--checkpoint] [--restart OLD_RUN] [--pause-at-frame N]\n"
    "CPU defaults to double. Metal supports single precision. --dry-run omits --out.\n"
    "Restart reads a checkpoint into a new output folder. Frame 0 is the initial condition.\n";
}
struct Options {
  fs::path input,grid,out,database;
  Recovery recovery;
  bool gpu=false,single=false,check=false;
};
Options parse(int argc,char** argv) {
  Options o; std::string device="cpu",precision;
  std::set<std::string> used;
  for(int i=1;i<argc;++i) {
    std::string opt=argv[i];
    if(opt=="--help" || opt=="-h") {help(); std::exit(0);}
    require(used.insert(opt).second,"duplicate argument "+opt);
    if(opt=="--dry-run") {o.check=true; continue;}
    if(opt=="--checkpoint") {o.recovery.save=true; continue;}
    require(i+1<argc,"missing value for "+opt);
    std::string value=argv[++i];
    require(!value.empty() && !value.starts_with("--"),"missing value for "+opt);
    if(opt=="--case") o.input=value;
    else if(opt=="--grid") o.grid=value;
    else if(opt=="--out") o.out=value;
    else if(opt=="--database") o.database=value;
    else if(opt=="--restart") {o.recovery.from=value; o.recovery.save=true;}
    else if(opt=="--pause-at-frame") {
      require(value.size()<=9 && value.find_first_not_of("0123456789")==std::string::npos,
              "--pause-at-frame needs a nonnegative frame index");
      o.recovery.pause=std::stoi(value); o.recovery.save=true;
    }
    else if(opt=="--device") device=value;
    else if(opt=="--precision") precision=value;
    else throw std::runtime_error("unknown option "+opt);
  }
  require(!o.input.empty() && !o.grid.empty() && (o.check || !o.out.empty()),"supply --case, --grid and --out (see --help)");
  require(!o.check || !o.recovery.save,"--dry-run cannot create or resume checkpoints");
  require(device=="cpu" || device=="gpu","expected --device cpu or gpu");
  o.gpu=device=="gpu";
  if(precision.empty()) precision=o.gpu?"single":"double";
  require(precision=="single" || precision=="double","expected --precision single or double");
  o.single=precision=="single";
  require(o.single || !o.gpu,"Metal requires single precision");
#ifndef __APPLE__
  require(!o.gpu,"the Metal backend requires macOS");
#endif
  if(o.database.empty()) {
    const char* db=std::getenv("SOLAR_FLUIDS");
    if(db && *db) o.database=db;
    else {
      fs::path exe=argv[0];
      if(!exe.has_parent_path() && std::getenv("PATH")) {
        std::istringstream p(std::getenv("PATH")); std::string dir;
        while(std::getline(p,dir,':')) if(fs::is_regular_file(fs::path(dir)/exe)) {exe=fs::path(dir)/exe; break;}
      }
      o.database=fs::canonical(exe).parent_path().parent_path().parent_path()/"fluids/data";
    }
  }
  return o;
}
double rate_limit(const Case& c,const State& q) {
  const auto& s=c.setup;
  double rate=safe_rate(s,q.u);
  Index st=strides(s);
  // Conservative transport needs a compatible velocity before the first sweep.
  double largest=0;
  cells(s,[&](int i,int j,int k,size_t n) {
    double r0=s.axisymmetric?s.lines[0][i]/centre(s,0,i):1.;
    double r1=s.axisymmetric?s.lines[0][i+1]/centre(s,0,i):1.;
    double div=(r1*q.u[0][n+1]-r0*q.u[0][n])/width(s,0,i)
              +(q.u[2][n+st[2]]-q.u[2][n])/width(s,2,k);
    if(s.n(1)>1) div+=(q.u[1][n+st[1]]-q.u[1][n])/width(s,1,j);
    largest=std::max(largest,std::abs(div));
  });
  require(largest<=1.e-10*std::max(rate,1.e-12),"initial velocity is not divergence free at walls or inlets. Match through-flow to the inflow or start at rest");
  return rate;
}
double dt_limit(const Case& c) {
  double dt=std::min(c.t_end,c.dt_cap);
  if(c.transport) return dt;
  const auto& s=c.setup;
  if(s.sigma>0)
    dt=std::min(dt,c.sigma_factor*std::sqrt((s.rho[0]+s.rho[1])*std::pow(c.hmin,3)/(4*pi*s.sigma)));
  double g=std::sqrt(length2(s.gravity));
  if(g>0) dt=std::min(dt,std::sqrt(c.cfl*c.hmin/g));
  return dt;
}
void integrate(const Case& c,State& q,Run& r,double rate,const Recovery& options) {
  auto& s=c.setup;
  auto solver=make_stepper(s);
  OutputChecks archive;
  auto checkpoint=[&](const fs::path& from) {
    std::ostringstream settings;
    describe(settings,c);
    Checkpoint file(c,r.out,from,settings.str());
    double elapsed=r.seconds();
    file.state(r.step,r.frame,r.time,r.dt,elapsed,rate,r.pressure_misses,r.viscous_misses,
               r.pressure_refinements,r.peak_first_pressure,r.initial,r.flux,r.balance,r.max_balance,
               r.peak_div,r.peak_pr,r.peak_vr,r.peak_shear,r.min_c,r.max_c);
    file.state(q.c,q.p,q.u[0],q.u[1],q.u[2]);
    file.log("history.csv",r.history); file.log("probes.csv",r.probes);
    file.finish(c,r.frame,r.step,r.time,7,archive);
    if (!from.empty()) r.elapsed=elapsed;
  };
  if (!options.from.empty()) {
    checkpoint(options.from);
    require(options.pause<0 || options.pause>=r.frame,"pause index precedes the next output");
  }
  const bool cached=c.period>0 && s.n(1)>1 && c.closed;
  // A checkpoint stores the instantaneous velocity. At the reversal that
  // velocity can be zero, so reconstruct the reference independently.
  if (cached && !options.from.empty()) vortex_velocity(c,0,q.u);
  solver->initialize(q,r.step);
  auto save=[&] {
    r.history.flush(); r.probes.flush();
    r.write_frame(q);
    if (options.save && r.time<c.t_end) checkpoint({});
    r.status("running");
    std::cout << std::setprecision(8) << "step " << r.step << "  t " << r.time << "  dt " << r.dt
              << "  max|u| " << r.values.speed << "  balance " << r.balance << "  div " << r.stats.max_divergence
              << "  " << r.seconds() << " s" << std::endl;
  };
  if (options.from.empty()) { r.observe(q); save(); }
  else { checkpoint({}); r.status("running"); }
  double limit=dt_limit(c);
  double lost=0;
  while(r.time<c.t_end) {
    if (options.paused(r.frame,r.time,c.t_end)) { r.status("paused"); return; }
    require(r.step<c.max_steps,"max_steps reached before t_end");
    double goal=std::min(r.frame*c.interval,c.t_end);
    if(c.t_end-goal<=32*std::numeric_limits<double>::epsilon()*c.t_end) goal=c.t_end;
    double cap=rate>0?std::min(limit,c.cfl/rate):limit;
    double left=(goal-r.time)-lost;
    bool frame=left-cap<=32*std::numeric_limits<double>::epsilon()*goal;
    double dt=frame?left:cap;
    require(dt>0 && r.time+dt>r.time && (!s.single || float(dt)>0),"invalid or vanishing time step");
    if(cached) {
      solver->scale_transport_velocity(std::cos(pi*(r.time+.5*dt)/c.period));
    } else if(c.period>0) {
      vortex_velocity(c,r.time+.5*dt,q.u);
      solver->set_velocity(q.u);
    }
    auto status=solver->step(dt,c.transport);
    // Compensate accumulation between output times. Even a roundoff-sized
    // extra step can spuriously amplify the pressure correction through 1/dt.
    double adjusted=dt+lost, next=r.time+adjusted;
    lost=frame?0.:adjusted-(next-r.time);
    r.time=frame?goal:next; r.dt=dt; ++r.step;
    require(std::isfinite(status.net_volume_in) && std::isfinite(status.max_divergence) &&
            std::isfinite(status.max_rate) && std::isfinite(status.pressure_residual) &&
            std::isfinite(status.viscous_residual),"non-finite step diagnostics");
    r.record(status);
    require(r.min_c>=-1.e-6 && r.max_c<=1+1.e-6,"unbounded phase fraction");
    require(status.max_divergence*dt<1.e-3,"projection left excessive divergence");
    if(!c.transport) rate=status.max_rate;
    if(frame || r.step%c.history_every==0) {
      solver->download(q);
      if(c.period>0) vortex_velocity(c,r.time,q.u);
      r.observe(q);
      if(frame) save();
    }
  }
  if(r.pressure_misses || r.viscous_misses)
    std::cerr << "warning: residuals above requested tolerance at " << r.pressure_misses
              << " pressure and " << r.viscous_misses << " viscous solves. Review status.json.\n";
  r.status("complete");
  if (options.save) checkpoint({});
}
} // namespace
int run(int argc,char** argv) {
  auto o=parse(argc,argv);
  if(read_json(o.input.string()).text("mode")=="compressible")
    return shock::run_shock(o.input,o.grid,o.database,o.out,o.gpu,o.single,o.check,o.recovery);
  auto c=read_case(o.input,o.grid,o.database);
  c.setup.gpu=o.gpu; c.setup.single=o.single;
  for(auto& w:c.warnings) std::cerr << "warning: " << w << '\n';
  State q=initial_state(c);
  double rate=rate_limit(c,q);
  if(o.check) {
    std::cout << "{\n"; describe(std::cout,c);
    std::cout << ",\n  \"initial_rate\":" << rate << ",\"dt_limit\":" << dt_limit(c) << "\n}\n";
    return 0;
  }
  std::cout << "SOLAR  " << c.name << "  " << c.count << " cells  " << c.blocks << " blocks  "
            << (o.gpu?"Metal":"CPU") << (o.single?" single":" double") << std::endl;
  Run r(c,o.out);
  try {integrate(c,q,r,rate,o.recovery);}
  catch(const std::exception& e) {r.status("failed",e.what()); throw;}
  return 0;
}
} // namespace solar
int main(int argc,char** argv) {
  try {return solar::run(argc,argv);}
  catch(const std::exception& e) {std::cerr << "solar: " << e.what() << '\n'; return 1;}
}
