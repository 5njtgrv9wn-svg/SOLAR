// Read "kind id property T p shear" and print a value or a table's largest error.
// An "eos id range" query prints two flags for declared bounds and temperature in range.
#include <iostream>
#include "../fluid.hpp"
int main(int n, char** v) try {
  std::string data = n > 1 ? v[1] : solar::default_data(), kind, id, prop; std::map<std::string, solar::Fluid> fluids; double T, p, g;
  while (std::cin >> kind >> id >> prop >> T >> p >> g) {
    if (kind == "pair") { size_t k = id.find("__"); printf("%.17g\n", solar::pair(id.substr(k + 2), id.substr(0, k), data).surface_tension.eval(T, p)); continue; }
    if (!fluids.count(id)) fluids[id] = solar::load(id, data);
    const auto& f = fluids[id];
    if (kind == "eos") {
      if (!f.has_eos) return 1;
      if (prop == "range") {
        printf("%d %d\n", f.eos.has_temperature_range(), f.eos.in_range(T));
        continue;
      }
      double rho = f.eos.rho(p,T);
      printf("%.17g\n", prop == "rho" ? rho : f.eos.sound_speed(p,rho));
      continue;
    }
    const auto& m = f.get(prop);
    if (kind == "table") {
      auto t = prop == "density" ? solar::make_rho_table(f, m.T_lo, m.T_hi) : solar::make_mu_table(f, m.T_lo, m.T_hi);
      double worst = t.head.max_error;  // points unrelated to the ones make_table tests
      for (int i = 0; i < 97; i++) for (int j = 0; j < (m.depends_on_shear() ? 53 : 1); j++) {
        double x = m.T_lo + (m.T_hi - m.T_lo) * i / 96.0, s = 1e-3 * std::pow(1e8, j / 52.0);
        double w = prop == "density" ? fluid_table_rho(t.head, t.values.data(), float(x)) : fluid_table_mu(t.head, t.values.data(), float(x), float(s));
        worst = std::max(worst, std::abs(w / m.eval(x, 101325, s) - 1));
      }
      printf("%.17g\n", worst);
      if (n > 2) fprintf(stderr, "%s %s %d x %d, error %.2g\n", id.c_str(), prop.c_str(), t.head.nT, t.head.ng, worst);
    } else printf("%.17g\n", m.eval(T, p, g));
  }
} catch (std::exception& e) { fprintf(stderr, "%s\n", e.what()); return 1; }
