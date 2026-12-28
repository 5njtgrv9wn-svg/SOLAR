// Host boundary between the case reader and a low-speed integrator. SI units.
// No database, JSON, Apple framework, or filesystem dependency here.
#pragma once
#include <array>
#include <cstddef>
#include <memory>
#include <string>
#include <vector>

namespace solar {
using Vec3 = std::array<double,3>;
using Field = std::vector<double>;
using VectorField = std::array<Field,3>;
struct ShearLaw {
  Field log_mu;                                  // empty for Newtonian fluids, use Setup::mu
  double log_g0 = 0, inv_dlog_g = 0;             // linear interpolation in log(shear rate / s^-1)
};

struct Setup {
  VectorField lines;                            // grid nodes, without ghosts
  std::array<bool,3> periodic{};
  bool axisymmetric = false;
  std::vector<int> flags;                       // padded, encoding in lowspeed/flow.h
  Field patches;                                // 8 doubles per row, indexed by flags >> 4
  std::array<double,2> rho{}, mu{};              // first fluid has c=1
  std::array<ShearLaw,2> shear;
  Vec3 gravity{};
  double sigma = 0;
  bool gpu = false, single = false;
  double tolerance = 0;                         // 0 selects precision-specific default
  bool uses_viscosity() const {
    return mu[0]>0 || mu[1]>0 || !shear[0].log_mu.empty() || !shear[1].log_mu.empty();
  }
  bool project_at_start() const {
    return uses_viscosity() && (sigma>0 || gravity[0]!=0 || gravity[1]!=0 || gravity[2]!=0);
  }
  int n(int d) const { return int(lines[d].size()) - 1; }
  size_t size() const { return size_t(n(0)+6)*(n(1)+6)*(n(2)+6); }
  size_t index(int i, int j, int k) const {
    return size_t(i+3)+size_t(n(0)+6)*((j+3)+size_t(n(1)+6)*(k+3));
  }
};
struct State {
  Field c, p;                                    // cell centres, gauge pressure in Pa
  VectorField u;                                 // low faces plus high faces at n(d)
  void resize(size_t n) {
    c.resize(n); p.resize(n);
    for (auto& a : u) a.resize(n);
  }
};
struct Stats {
  double pressure_residual = 0, viscous_residual = 0;
  double first_pressure_residual = 0;
  bool pressure_refined = false;
  int pressure_iterations = 0, viscous_iterations = 0;
  double max_rate = 0;                           // maximum sum |u_d|/h_d, after projection
  double max_divergence = 0;                     // absolute, 1/s
  double c_min = 0, c_max = 0;
  double net_volume_in = 0;                      // phase 1, m3 this step (+ into domain)
  double max_shear = 0;                          // peak sampled shear rate when shear laws used
};
struct Stepper {
  virtual ~Stepper() = default;
  virtual void initialize(const State&, int completed_steps=0) = 0;
  virtual void set_velocity(const VectorField&) = 0;
  // Prescribed transport in a closed box. Scale from a fixed reference
  // supplied by initialize or set_velocity, including across zero crossings.
  virtual void scale_transport_velocity(double scale) = 0;
  virtual Stats step(double dt, bool transport_only = false) = 0;
  virtual void download(State&) = 0;             // return host state after synchronization
};
std::unique_ptr<Stepper> make_stepper(const Setup&);
} // namespace solar
