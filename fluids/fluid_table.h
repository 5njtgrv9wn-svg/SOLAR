// Lookup of tabulated fluid properties; compiles as C++ and as Metal.
// The table holds nT * ng floats, row by row in T: value[ig * nT + iT]. A size of 1 means constant.
// ln(mu) is stored over T and ln(shear rate); rho is stored directly over T with ng = 1.
#pragma once
#ifdef __METAL_VERSION__
#include <metal_stdlib>
#ifndef SOLAR_TABLE_SPACE
#define SOLAR_TABLE_SPACE device const
#endif
#define SOLAR_FN static inline
namespace solar_math { using metal::exp; using metal::log; using metal::max; using metal::min; }
#else
#include <algorithm>
#include <cmath>
#ifndef SOLAR_TABLE_SPACE
#define SOLAR_TABLE_SPACE const
#endif
#define SOLAR_FN inline
namespace solar_math { using std::exp; using std::log; using std::max; using std::min; }
#endif

struct FluidTableHead {   // 32 bytes, the same in C++ and Metal
  int nT, ng;             // points in T and in ln(shear rate)
  float T0, inv_dT;       // first temperature [K], 1/spacing (0 when nT = 1)
  float lng0, inv_dlng;   // first ln(shear rate), 1/spacing (0 when ng = 1)
  int offset;             // first value of this table in a shared buffer
  float max_error;        // largest relative error found against the double formula
};

// Bilinear value; T [K] and lng = ln(shear rate) outside the table take the edge value.
SOLAR_FN float fluid_table_value(FluidTableHead h, SOLAR_TABLE_SPACE float* v, float T, float lng) {
  float x = solar_math::min(solar_math::max((T - h.T0) * h.inv_dT, 0.0f), float(h.nT - 1));
  float y = solar_math::min(solar_math::max((lng - h.lng0) * h.inv_dlng, 0.0f), float(h.ng - 1));
  int i = solar_math::min(int(x), solar_math::max(h.nT - 2, 0)), j = solar_math::min(int(y), solar_math::max(h.ng - 2, 0));
  int di = h.nT > 1 ? 1 : 0, dj = h.ng > 1 ? h.nT : 0;
  float u = x - float(i), w = y - float(j);
  int k = h.offset + j * h.nT + i;
  float a = v[k] + (v[k + di] - v[k]) * u, b = v[k + dj] + (v[k + dj + di] - v[k + dj]) * u;
  return a + (b - a) * w;
}
SOLAR_FN float fluid_table_mu(FluidTableHead h, SOLAR_TABLE_SPACE float* v, float T, float shear) {
  return solar_math::exp(fluid_table_value(h, v, T, h.ng > 1 ? solar_math::log(solar_math::max(shear, 1e-20f)) : 0.0f));
}
SOLAR_FN float fluid_table_rho(FluidTableHead h, SOLAR_TABLE_SPACE float* v, float T) { return fluid_table_value(h, v, T, 0.0f); }
