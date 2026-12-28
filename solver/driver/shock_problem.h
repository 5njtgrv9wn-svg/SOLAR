#pragma once
#include "input.h"
#include "riemann.h"
#include "checkpoint.h"

namespace solar::shock {
struct Problem {
  Case c;
  std::array<EOS,2> eos;
  std::array<bool,2> explicit_eos{};
  int order=2;
  double line_interval=0;
  std::array<int,2> line_jk{};
  std::vector<Seven> states;                   // background then shapes in paint order
  std::array<double,2> coefficients(double alpha) const;
  double pressure(const Fields& q,size_t k) const;
  Fields initial();
};
Problem problem(const fs::path& file,const fs::path& grid,const fs::path& db,bool gpu,bool single);
int run_shock(const fs::path& input,const fs::path& grid,const fs::path& db,const fs::path& out,
              bool gpu,bool single,bool check,const Recovery&);
} // namespace solar::shock
