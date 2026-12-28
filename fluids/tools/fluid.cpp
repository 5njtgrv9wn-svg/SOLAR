// Query individual fluid records and find measured interfaces.
#include "../fluid.hpp"
#include <cerrno>
#include <cstdio>
#include <cstdlib>

namespace {
double number(const char* text) {
  char* end = nullptr;
  errno = 0;
  double value = std::strtod(text, &end);
  if (end == text || *end || errno == ERANGE || !std::isfinite(value))
    throw std::invalid_argument(std::string("invalid number: ") + text);
  return value;
}

int usage() {
  std::fprintf(stderr, "usage: fluid --list [category] | --pairs [id] | <id> [T [p [shear]]] | <id> <id> [T]\n");
  return 2;
}
}  // namespace

int main(int n, char** v) try {
  if (n < 2 || n > 5) return usage();
  const std::string cmd = v[1];
  if (cmd == "--list") {
    if (n > 3) return usage();
    for (const auto& id : solar::list_fluids(n > 2 ? v[2] : "")) {
      auto f = solar::load(id);
      auto& m = f.get("viscosity");
      std::printf("%-25s %-17s %7.2f to %7.2f K  %s\n", id.c_str(), m.name.c_str(), m.T_lo, m.T_hi, f.name.c_str());
    }
    return 0;
  }
  if (cmd == "--pairs") {
    if (n > 3) return usage();
    auto folder = std::filesystem::path(solar::default_data()) / "pairs";
    std::set<std::string> ids;
    for (const auto& f : std::filesystem::directory_iterator(folder))
      if (f.path().extension() == ".json") ids.insert(f.path().stem().string());
    for (const auto& key : ids) {
      size_t sep = key.find("__");
      if (sep == std::string::npos) throw std::runtime_error("invalid pair id " + key);
      auto a = key.substr(0, sep), b = key.substr(sep + 2);
      if (n == 3 && v[2] != a && v[2] != b) continue;
      auto m = solar::pair(a, b).surface_tension;
      std::printf("%-35s %-17s %7.2f to %7.2f K\n", key.c_str(), m.name.c_str(), m.T_lo, m.T_hi);
    }
    return 0;
  }
  char* end = nullptr;
  if (n > 2 && (std::strtod(v[2], &end), end == v[2])) {
    if (n > 4) return usage();
    double T = n > 3 ? number(v[3]) : 298.15;
    auto s = solar::pair(cmd, v[2]);
    std::printf("surface tension %.5g N/m at %g K%s\n", s.sigma(T), T,
                s.surface_tension.in_range(T) ? "" : "  (outside the valid range, edge value)");
    return 0;
  }
  const double T = n > 2 ? number(v[2]) : 298.15;
  const double p = n > 3 ? number(v[3]) : 101325;
  const double g = n > 4 ? number(v[4]) : 1;
  auto f = solar::load(cmd);
  std::printf("%s at %g K, %g Pa, shear rate %g /s\n", f.name.c_str(), T, p, g);
  for (auto& [k, m] : f.models)
    std::printf("  %-22s %-12.5g %s%s\n", k.c_str(), m.eval(T, p, g), m.name.c_str(),
                m.in_range(T, p, m.depends_on_shear() ? g : 0) ? "" : "  (outside the valid range)");
} catch (const std::exception& e) { std::fprintf(stderr, "%s\n", e.what()); return 1; }
