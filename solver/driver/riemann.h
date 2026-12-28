// Compressible driver / kernel contract. SI, absolute pressure, setup order xyz.
// Same padded grid and flags as the low-speed mode. No gravity or viscosity.
#pragma once
#include "contract.h"
namespace solar::shock {
using Seven = std::array<double,7>;
using Fields = std::array<Field,7>;
// Conservative: m1, m2, rho*u, rho*v, rho*w, total E per unit volume, alpha1.
// State passed to initialize() and download() uses these seven quantities.
enum Variable { M1, M2, MX, MY, MZ, ENERGY, ALPHA };
struct EOS {double gamma=1.4, pinf=0.;};
inline double uniform_width(const Setup& grid,int d) {
  return (grid.lines[d].back()-grid.lines[d].front())/grid.n(d);
}
// Dry-run preflight uses the same rounded conservative state as initialize().
void check_initial(const Setup&,const std::array<EOS,2>&,const Fields&);
struct Config {
  Setup grid;
  std::array<EOS,2> eos;
  double cfl=.4;                            // sum of directional wave Courant numbers
  int order=2;                              // 1 = Euler, 2 = limited SSPRK2
  bool pressure_repair=true;                // shared face correction for liquid pressure
};
struct Report {
  double dt=0, rate=0;                      // accepted dt and wave speed / spacing [1/s]
  int retries=0;                            // rejected attempts before the accepted step
  int repairs=0;                            // connected pressure repair patches on this step
  bool first_order=false;                   // true for fallback or order=1
  double alpha_min=0,alpha_max=0,min_m1=0,min_m2=0,min_p=0,min_c2=0;
  Seven influx{};                           // signed integrated conserved units into domain, ignore [6]
};
struct Integrator {
  virtual ~Integrator()=default;
  virtual void initialize(const Fields&,double previous_rate=0)=0;
  virtual Report step(double dt_ceiling)=0; // limits by CFL, retries invalid steps, throws on failure
  virtual void download(Fields&)=0;
};
std::unique_ptr<Integrator> make_integrator(const Config&);
} // namespace solar::shock
