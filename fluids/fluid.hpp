// Solar fluids database in C++20: solar::load("water").mu(293.15). Format in FORMAT.md, same calls as api.py.
// SI units: K, Pa, kg/m3, Pa.s, W/m/K, J/kg/K, N/m. Double precision on the CPU; make_mu_table and
// make_rho_table sample the formulas for the GPU (lookup in fluid_table.h).
#pragma once
#include <algorithm>
#include <filesystem>
#include <memory>
#include <set>
#include "fluid_table.h"
#include "json.h"

namespace solar {

// eval() takes the edge value outside the T and p ranges. in_range() checks all inputs.
// Direct formulas continue outside the shear interval with a 1e-12/s floor on shifted rates.
// Table lookup uses the nearest sampled endpoint outside its interval.
class Model {
  enum Kind { Constant, Polynomial, ExpPolynomial, PowerSum, Sutherland, PowerT, Vogel, Walther, IdealGas, LinearDensity,
              Tait, Antoine, Guggenheim, PowerLaw, Carreau, Cross, HerschelBulkley, Casson } kind = Constant;
  std::vector<double> a, b;          // series coefficients
  double c[6] = {0, 0, 0, 0, 0, 0};  // named constants, in the order of the table in the constructor
  std::shared_ptr<Model> density;    // Walther gives nu, so it needs rho
  enum { NoShift, Arrhenius, Wlf, FromModel } shift = NoShift;
  double s[3] = {0, 0, 0};
  std::shared_ptr<Model> shift_model;
  enum { NoPressure, Barus, Roelands } pressure = NoPressure;
  double pc = 0, pp0 = 101325;

  double at_temperature(double T, double p) const {
    switch (kind) {
      case Constant: return c[0];
      case Polynomial: case ExpPolynomial: {
        double x = T - c[0], v = 0;
        for (size_t i = a.size(); i-- > 0;) v = v * x + a[i];
        return kind == Polynomial ? v : std::exp(v);
      }
      case PowerSum: {
        double v = 0;
        for (size_t i = 0; i < a.size(); i++) v += a[i] * std::pow(T / c[1], b[i]);
        return c[0] * v;
      }
      case Sutherland: return c[0] * std::pow(T / c[1], 1.5) * (c[1] + c[2]) / (T + c[2]);
      case PowerT: return c[0] * std::pow(T / c[1], c[2]);
      case Vogel: return c[0] * std::exp(c[1] / (T - c[2]));
      case Walther: return (std::pow(10, std::pow(10, c[0] - c[1] * std::log10(T))) - 0.7) * 1e-6 * density->eval(T, p);
      case IdealGas: return p / (c[0] * T);
      case LinearDensity: return c[0] * (1 - c[1] * (T - c[2])) * (c[4] > 0 ? 1 + (p - c[3]) / c[4] : 1);
      case Tait: return c[0] * (1 - c[1] * (T - c[2])) / (1 - c[5] * std::log((c[4] + p) / (c[4] + c[3])));
      case Antoine: return std::pow(10, c[0] - c[1] / (T + c[2]));
      case Guggenheim: { double t = std::max(0.0, 1 - T / c[1]); return c[0] * std::pow(t, c[2]) * (1 + c[3] * t); }
      default: return NAN;
    }
  }
  double at_shear(double g) const {
    switch (kind) {
      case PowerLaw: return std::min(std::max(c[0] * std::pow(g, c[1] - 1), c[2]), c[3]);
      case Carreau: return c[1] + (c[0] - c[1]) * std::pow(1 + std::pow(c[2] * g, c[3]), (c[4] - 1) / c[3]);
      case Cross: return c[1] + (c[0] - c[1]) / (1 + std::pow(c[2] * g, c[3]));
      case HerschelBulkley: return c[1] * std::pow(g, c[2] - 1) - c[0] * std::expm1(-c[3] * g) / g;
      case Casson: { double r = std::sqrt(c[1]) - std::sqrt(c[0] / g) * std::expm1(-std::sqrt(c[2] * g)); return r * r; }
      default: return NAN;
    }
  }

 public:
  double T_lo = 0, T_hi = INFINITY, shear_lo = 0, shear_hi = 0;  // shear range 0,0 when not stated
  std::string name, source;
  bool depends_on_shear() const { return kind >= PowerLaw; }
  double p_lo = -INFINITY, p_hi = INFINITY;
  bool in_range(double T, double p = 101325, double g = 0) const {
    return T >= T_lo && T <= T_hi && p >= p_lo && p <= p_hi && (shear_hi == 0 || (g >= shear_lo && g <= shear_hi));
  }

  Model() = default;
  explicit Model(const Json& j, std::shared_ptr<Model> rho = nullptr) : density(rho) {
    struct Row { const char* name; Kind kind; std::vector<const char*> keys; };
    static const std::vector<Row> rows = {
      {"constant", Constant, {"value"}}, {"polynomial", Polynomial, {"T_ref?"}}, {"exp_polynomial", ExpPolynomial, {"T_ref?"}},
      {"power_sum", PowerSum, {"scale", "T_ref"}}, {"sutherland", Sutherland, {"ref", "T0", "S"}},
      {"power_law_T", PowerT, {"ref", "T0", "n"}}, {"vogel", Vogel, {"A", "B", "C"}}, {"walther", Walther, {"A", "B"}},
      {"ideal_gas", IdealGas, {"R"}}, {"linear_density", LinearDensity, {"rho0", "beta", "T0", "p0", "K?"}},
      {"tait", Tait, {"rho0", "beta", "T0", "p0", "B", "C"}}, {"antoine", Antoine, {"A", "B", "C"}},
      {"guggenheim", Guggenheim, {"sigma0", "Tc", "n", "b?"}}, {"power_law", PowerLaw, {"K", "n", "mu_min", "mu_max"}},
      {"carreau_yasuda", Carreau, {"mu0", "mu_inf", "lambda", "a", "n"}}, {"cross", Cross, {"mu0", "mu_inf", "lambda", "m"}},
      {"herschel_bulkley", HerschelBulkley, {"tau_y", "K", "n", "m"}}, {"casson", Casson, {"tau_y", "mu_c", "m"}}};
    name = j.text("model"); source = j.has("source") ? j.text("source") : "";
    auto row = std::find_if(rows.begin(), rows.end(), [&](const Row& r) { return name == r.name; });
    if (row == rows.end()) throw std::runtime_error("unknown model \"" + name + "\"");
    kind = row->kind;
    const Json& q = j.at("params");
    for (size_t i = 0; i < row->keys.size(); i++) {
      std::string k = row->keys[i]; bool optional = k.back() == '?';  // a missing optional constant is 0
      if (optional) k.pop_back();
      c[i] = optional && q.is_null(k) ? 0 : q.number(k);
    }
    auto list = [](const Json& obj, const char* k) {
      std::vector<double> v;
      for (auto& x : obj.at(k).arr) {
        if (x.type != Json::Number) throw std::runtime_error(std::string("expected numbers in ") + k);
        v.push_back(x.num);
      }
      if (v.empty()) throw std::runtime_error(std::string("expected a nonempty array in ") + k);
      return v;
    };
    if (kind == Polynomial || kind == ExpPolynomial || kind == PowerSum) a = list(q, "a");
    if (kind == PowerSum && (b = list(q, "b")).size() != a.size()) throw std::runtime_error("power_sum: a and b differ in length");
    if (kind == Walther && !density) throw std::runtime_error("walther needs a density");
    auto bounds = [&](const char* k, double& lo, double& hi) {
      if (j.is_null(k)) return;
      auto v = list(j, k);
      if (v.size() != 2 || v[0] > v[1]) throw std::runtime_error(std::string("invalid ") + k);
      lo = v[0]; hi = v[1];
    };
    bounds("T_range", T_lo, T_hi);
    bounds("p_range", p_lo, p_hi);
    bounds("shear_range", shear_lo, shear_hi);
    if (!j.is_null("shear_range") && !(0 <= shear_lo && shear_lo < shear_hi))
      throw std::runtime_error("invalid shear_range");
    if (!j.is_null("shift")) {
      const Json& h = j.at("shift"); std::string t = h.text("type"); s[0] = h.number("T0");
      if (t == "arrhenius") { shift = Arrhenius; s[1] = h.number("Ea_over_R"); }
      else if (t == "wlf") { shift = Wlf; s[1] = h.number("C1"); s[2] = h.number("C2"); }
      else if (t == "model") { shift = FromModel; shift_model = std::make_shared<Model>(h.at("viscosity"), rho); }
      else throw std::runtime_error("unknown shift \"" + t + "\"");
    }
    if (!j.is_null("pressure")) {
      const Json& h = j.at("pressure"); std::string t = h.text("model"); pp0 = h.at("params").number("p0");
      if (t == "barus") { pressure = Barus; pc = h.at("params").number("alpha"); }
      else if (t == "roelands") { pressure = Roelands; pc = h.at("params").number("z"); }
      else throw std::runtime_error("unknown pressure model \"" + t + "\"");
    }
  }

  // Temperature [K], pressure [Pa], shear rate [1/s] (used by shear-rate models only).
  double eval(double T, double p = 101325, double shear = 0) const {
    if (!std::isfinite(T) || !std::isfinite(p) || !std::isfinite(shear) || shear < 0)
      throw std::invalid_argument("expected finite temperature, pressure and nonnegative shear rate");
    double v;
    T = std::min(std::max(T, T_lo), T_hi); p = std::min(std::max(p, p_lo), p_hi);
    if (depends_on_shear()) {
      double aT = shift == Arrhenius ? std::exp(s[1] * (1 / T - 1 / s[0]))
                : shift == Wlf       ? std::pow(10, -s[1] * (T - s[0]) / (s[2] + T - s[0]))
                : shift == FromModel ? shift_model->eval(T) / shift_model->eval(s[0]) : 1;
      v = aT * at_shear(std::max(shear * aT, 1e-12));
    } else v = at_temperature(T, p);
    if (pressure == Barus) v *= std::exp(pc * (p - pp0));
    if (pressure == Roelands) v *= std::exp((std::log(v) + 9.67) * (std::pow(1 + 5.1e-9 * (p - pp0), pc) - 1));
    if (!std::isfinite(v)) throw std::domain_error("nonfinite property: " + name);
    return v;
  }
};

// Ideal, stiffened and Noble-Abel stiffened gas: p = (gamma-1) rho (e-q) / (1-b rho) - gamma p_inf.
struct Eos {
  double gamma = 0, p_inf = 0, cv = 0, q = 0, b = 0;
  // EOS formulas use the supplied state unchanged. Check the temperature separately.
  double T_lo = 0, T_hi = INFINITY;
  bool has_temperature_range() const { return std::isfinite(T_hi); }
  bool in_range(double T) const { return std::isfinite(T) && T > 0 && T >= T_lo && T <= T_hi; }
  double rho(double p, double T) const { return 1 / (b + (gamma - 1) * cv * T / (p + p_inf)); }
  double sound_speed(double p, double rho) const { return std::sqrt(gamma * (p + p_inf) / (rho * (1 - b * rho))); }
};

struct Fluid {
  std::string id, name, category;
  bool gas = false, has_eos = false;
  std::map<std::string, Model> models;  // density, viscosity, thermal_conductivity, heat_capacity, speed_of_sound, ...
  Eos eos;
  mutable std::set<std::string> clamped;  // properties asked for outside their range (not thread safe)
  bool has(const std::string& k) const { return models.count(k) > 0; }
  const Model& get(const std::string& k) const {
    auto it = models.find(k);
    if (it == models.end()) throw std::runtime_error(id + " has no " + k + " in the database");
    return it->second;
  }
  double value(const std::string& k, double T, double p = 101325, double g = 0) const {
    const Model& m = get(k);
    if (!m.in_range(T, p, g)) clamped.insert(k);
    return m.eval(T, p, g);
  }
  double rho(double T, double p = 101325) const { return value("density", T, p); }
  double mu(double T, double p = 101325, double g = 0) const { return value("viscosity", T, p, g); }
  double k(double T) const { return value("thermal_conductivity", T); }
  double cp(double T) const { return value("heat_capacity", T); }
  double c(double T) const { return value("speed_of_sound", T); }
  double p_vap(double T) const { return value("vapor_pressure", T); }
  double latent_heat(double T) const { return value("latent_heat", T); }
};
struct Pair {
  std::string id;
  Model surface_tension;
  mutable std::set<std::string> clamped{};
  double sigma(double T) const {
    if (!surface_tension.in_range(T)) clamped.insert("surface_tension");
    return surface_tension.eval(T);
  }
};

// The data folder next to this header, unless SOLAR_FLUIDS names another.
inline std::string default_data() {
  if (const char* e = std::getenv("SOLAR_FLUIDS"); e && *e) return e;
  const auto local = std::filesystem::path(__FILE__).parent_path() / "data";
  if (std::filesystem::is_directory(local / "fluids")) return local.string();
  // A relative include path can be resolved from either Solar or Solar/solver.
  for (const char* dir : {"fluids/data", "../fluids/data", "data"})
    if (std::filesystem::is_directory(std::filesystem::path(dir) / "fluids")) return dir;
  return local.string();
}

inline Fluid load(const std::string& id, const std::string& data = default_data()) {
  Json j = read_json(data + "/fluids/" + id + ".json");
  try {
    Fluid f; f.id = j.text("id"); f.name = j.text("name"); f.category = j.text("category"); f.gas = j.text("phase") == "gas";
    if (id != f.id) throw std::runtime_error("id and file name differ");
    auto rho = std::make_shared<Model>(j.at("properties").at("density"));
    for (auto& [k, m] : j.at("properties").obj) f.models[k] = Model(m, rho);
    if (!j.is_null("speed_of_sound")) f.models["speed_of_sound"] = Model(j.at("speed_of_sound"), rho);
    if (!j.is_null("eos")) {
      const Json& e = j.at("eos"); std::string t = e.text("type");
      auto opt = [&](const char* k) { return e.is_null(k) ? 0.0 : e.number(k); };
      f.has_eos = true; f.eos.gamma = e.number("gamma");
      if (f.eos.gamma <= 1) throw std::runtime_error("expected gamma > 1");
      if (t == "ideal_gas") f.eos.cv = e.number("R") / (f.eos.gamma - 1);
      else if (t == "stiffened_gas" || t == "noble_abel_stiffened_gas") { f.eos.p_inf = e.number("p_inf"); f.eos.cv = opt("cv"); f.eos.q = opt("q"); f.eos.b = opt("b"); }
      else throw std::runtime_error("unknown eos \"" + t + "\"");
      if (f.eos.cv <= 0 || f.eos.b < 0) throw std::runtime_error("invalid EOS heat capacity or co-volume");
      if (!e.is_null("T_range")) {
        const auto& limits = e.at("T_range").arr;
        if (limits.size() != 2 || limits[0].type != Json::Number || limits[1].type != Json::Number ||
            !(0 < limits[0].num && limits[0].num <= limits[1].num && std::isfinite(limits[1].num)))
          throw std::runtime_error("invalid EOS T_range");
        f.eos.T_lo = limits[0].num;
        f.eos.T_hi = limits[1].num;
      }
    }
    return f;
  } catch (std::exception& e) { throw std::runtime_error("fluid " + id + ": " + e.what()); }
}
inline Pair pair(std::string a, std::string b, const std::string& data = default_data()) {
  if (b < a) std::swap(a, b);
  Json j = read_json(data + "/pairs/" + a + "__" + b + ".json");
  if (j.text("id") != a + "__" + b) throw std::runtime_error("pair id and file name differ");
  return {j.text("id"), Model(j.at("surface_tension"))};
}

inline std::vector<std::string> list_fluids(const std::string& category = "", const std::string& data = default_data()) {
  std::vector<std::string> ids;
  for (const auto& file : std::filesystem::directory_iterator(data + "/fluids")) {
    if (file.path().extension() != ".json") continue;
    if (category.empty() || read_json(file.path().string()).text("category") == category)
      ids.push_back(file.path().stem().string());
  }
  std::sort(ids.begin(), ids.end());
  return ids;
}

struct FluidTable { FluidTableHead head{}; std::vector<float> values; };

// Samples f(T, g) (its logarithm when `log`) on uniform T and ln(g); doubles the points until the largest
// relative error between the samples is below `tol` or a direction reaches 4097 points. See head.max_error.
template <class F> FluidTable make_table(F f, bool log, bool in_T, bool in_g, double Tlo, double Thi, double glo, double ghi, double tol) {
  if (!(std::isfinite(Tlo) && std::isfinite(Thi) && Tlo <= Thi &&
        std::isfinite(glo) && std::isfinite(ghi) && 0 < glo && glo <= ghi &&
        std::isfinite(tol) && tol > 0))
    throw std::invalid_argument("invalid table bounds or tolerance");
  int nT = in_T && Thi > Tlo ? 9 : 1, ng = in_g && ghi > glo ? 33 : 1;
  while (true) {
    FluidTable t; double dT = nT > 1 ? (Thi - Tlo) / (nT - 1) : 0, dg = ng > 1 ? std::log(ghi / glo) / (ng - 1) : 0;
    t.head = {nT, ng, float(Tlo), nT > 1 ? float(1 / dT) : 0.f, float(std::log(glo)), ng > 1 ? float(1 / dg) : 0.f, 0, 0};
    for (int j = 0; j < ng; j++)
      for (int i = 0; i < nT; i++) {
        double v = f(Tlo + i * dT, glo * std::exp(j * dg));
        if (!(float(v) > 0) || !std::isfinite(float(v))) throw std::domain_error("table needs positive float values");
        t.values.push_back(float(log ? std::log(v) : v));
      }
    double eT = 0, eg = 0;
    auto error = [&](double i, double j) {
      double T = Tlo + i * dT, lg = std::log(glo) + j * dg, v = f(T, std::exp(lg));
      double w = fluid_table_value(t.head, t.values.data(), float(T), float(lg));
      return std::abs((log ? std::exp(w) : w) / v - 1);
    };
    for (int j = 0; j < ng; j++) for (int i = 0; i + 1 < nT; i++) eT = std::max(eT, error(i + 0.5, j));
    for (int j = 0; j + 1 < ng; j++) for (int i = 0; i < nT; i++) eg = std::max(eg, error(i, j + 0.5));
    double both = 0;
    for (int j = 0; j < std::max(ng - 1, 1); j++) for (int i = 0; i < std::max(nT - 1, 1); i++) both = std::max(both, error(nT > 1 ? i + 0.5 : 0, ng > 1 ? j + 0.5 : 0));
    t.head.max_error = float(std::max({eT, eg, both}));
    bool moreT = eT > tol / 2 && nT < 4097, moreg = eg > tol / 2 && ng < 4097;
    if (t.head.max_error <= tol || (!moreT && !moreg)) return t;
    if (moreT) nT = 2 * nT - 1;
    if (moreg) ng = 2 * ng - 1;
  }
}
// Viscosity over [Tlo, Thi] and shear rates [glo, ghi] at pressure p. Tlo = Thi makes it isothermal.
inline FluidTable make_mu_table(const Fluid& f, double Tlo, double Thi, double p = 101325, double glo = 1e-3, double ghi = 1e5, double tol = 1e-3) {
  const Model& m = f.get("viscosity");
  if (!m.in_range(Tlo, p, glo) || !m.in_range(Thi, p, ghi)) f.clamped.insert("viscosity");
  return make_table([&](double T, double g) { return m.eval(T, p, g); }, true, m.name != "constant", m.depends_on_shear(), Tlo, Thi, glo, ghi, tol);
}
inline FluidTable make_rho_table(const Fluid& f, double Tlo, double Thi, double p = 101325, double tol = 1e-3) {
  const Model& m = f.get("density");
  if (!m.in_range(Tlo, p) || !m.in_range(Thi, p)) f.clamped.insert("density");
  return make_table([&](double T, double) { return m.eval(T, p); }, false, m.name != "constant", false, Tlo, Thi, 1, 1, tol);
}

}  // namespace solar
