// Isothermal, generalized Newtonian rheology. A_E and A_K count logarithmic samples.
// The table endpoints are clamped. A one-sample table is a constant.
#include "../base/kernel.h"
FN real mu_lookup(ARGS_REF A, PTR table, int count, int d, real lng) {
  if (!count) return A.r[2 + d];
  if (count == 1) return exp(table[0]);
  real x = fmax(real(0), fmin(real(count - 1), (lng - A.r[9 + 2 * d]) * A.r[10 + 2 * d]));
  int i = int(x); if (i == count - 1) --i;
  return exp(table[i] + (x - real(i)) * (table[i + 1] - table[i]));
}

FN int pure_material(real a) {
  return a<=real(1e-6) ? 0 : (a>=real(1)-real(1e-6) ? 1 : -1);
}
FN real tangent_gradient(ARGS_REF A, PTR u, PTRI fl, PTR geo, PTR pv, PTR C, int c, int d, int e, int q) {
  int sd = STR(d), se = STR(e);
  real uc = real(0.5) * (u[c] + u[c + sd]);
  real left = real(0), right = real(0);
  for (int hi = 0; hi < 2; ++hi) {
    int nb = hi ? c + se : c - se, f = fl[nb];
    real g = real(0);
    if (is_fluid(f))
      g = real(0.5) * ((u[nb] - u[c]) + (u[nb + sd] - u[c + sd])) / GC(e, q + hi);
    else if (ftype(f) == T_WALL || ftype(f) == T_INFLOW)
      g = real(2) * (pv[8 * (f >> 4) + d] - uc) / GW(e, q);
    if (hi) right = g; else left = -g;
  }
  // A continuous tangential velocity can have two different normal slopes.
  // Avoid differencing through a material change when a pure stencil exists.
  int m = pure_material(C[c]);
  if (m >= 0 && is_fluid(fl[c-se]) && is_fluid(fl[c+se])) {
    bool lo = pure_material(C[c-se]) == m, hi = pure_material(C[c+se]) == m;
    if (lo != hi) {
      int side = hi ? 1 : -1, a = c+side*se, b = a+side*se;
      real g = hi ? right : left;
      if (!is_fluid(fl[b]) || pure_material(C[b]) != m) return g;
      real h1 = GC(e,q+int(hi)), h2 = GC(e,q+int(hi)+side);
      real next = real(0.5)*real(side)*((u[b]-u[a])+(u[b+sd]-u[a+sd]))/h2;
      real slope = g + (g-next)*h1/(h1+h2);
      return fmin(fmax(slope,fmin(real(0),real(2)*g)),fmax(real(0),real(2)*g));
    }
  }
  return real(0.5) * (left + right);
}
FN real sqr_flow(real x) { return x * x; }
KERNEL(properties)(ARGS, IN(C, 1), IN(u, 2), IN(v, 3), IN(w, 4), INI(fl, 5), IN(geo, 6), IN(pv, 7),
                   IN(law0, 8), IN(law1, 9), OUT(rho, 10), OUT(mu, 11), OUT(shear, 12), POS) {
  CELL; shear[c] = real(0);
  if (fl[c] != 0) return;
  rho[c] = mix_rho(A, C[c]);
  real m0 = A.r[2], m1 = A.r[3];
  if (A_E || A_K) {
    real norm2 = real(2) * (sqr_flow((u[c + 1] - u[c]) / GW(0, i)) + sqr_flow((w[c + SXY] - w[c]) / GW(2, k)));
    if (A_AXI) norm2 += real(2) * sqr_flow(real(0.5) * (u[c + 1] + u[c]) / RC(i));
    if (!A_2D) norm2 += real(2) * sqr_flow((v[c + SX] - v[c]) / GW(1, j));
    norm2 += sqr_flow(tangent_gradient(A, u, fl, geo, pv, C, c, 0, 2, k) + tangent_gradient(A, w, fl, geo, pv, C, c, 2, 0, i));
    if (!A_2D) {
      norm2 += sqr_flow(tangent_gradient(A, u, fl, geo, pv, C, c, 0, 1, j) + tangent_gradient(A, v, fl, geo, pv, C, c, 1, 0, i));
      norm2 += sqr_flow(tangent_gradient(A, v, fl, geo, pv, C, c, 1, 2, k) + tangent_gradient(A, w, fl, geo, pv, C, c, 2, 1, j));
    }
    shear[c] = sqrt(norm2);
    real lng = log(fmax(real(1e-20), shear[c]));
    m0 = mu_lookup(A, law0, A_E, 0, lng);
    m1 = mu_lookup(A, law1, A_K, 1, lng);
  }
  mu[c] = C[c] * m0 + (real(1) - C[c]) * m1;
}

// Count physical boundary transfers once, with a positive sign into the fluid domain.
// Periodic and interior fluxes cancel between neighbours. F is an integrated volume.
KERNEL(phase_budget)(ARGS, IN(F, 1), INI(fl, 2), OUT(delta, 3), POS) {
  CELL; if (fl[c] != 0) return;
  int s = STR(A_D);
  if (!is_fluid(fl[c - s])) delta[c] += F[c];
  if (!is_fluid(fl[c + s])) delta[c] -= F[c + s];
}

// One record per row, read only after synchronization.
KERNEL(flow_summary)(ARGS, IN(C, 1), IN(u, 2), IN(v, 3), IN(w, 4), INI(fl, 5), IN(geo, 6),
                     IN(delta, 7), IN(shear, 8), OUT(rows, 9), POS) {
  int j = int(t.x), k = int(t.y);
  real mn = real(1), mx = real(0), dv = real(0), rate = real(0), flux = real(0), g = real(0);
  for (int i = 0; i < A.n[0]; ++i) {
    int c = ID(i, j, k);
    if (fl[c] != 0) continue;
    real a = (RF(i) / RC(i)) * u[c], b = (RF(i + 1) / RC(i)) * u[c + 1];
    real d = (b - a) / GW(0, i) + (w[c + SXY] - w[c]) / GW(2, k);
    real r = fmax(fabs(a), fabs(b)) / GW(0, i) + fmax(fabs(w[c]), fabs(w[c + SXY])) / GW(2, k);
    real outgoing = (fmax(real(0), -a) + fmax(real(0), b)) / GW(0, i)
                  + (fmax(real(0), -w[c]) + fmax(real(0), w[c + SXY])) / GW(2, k);
    if (!A_2D) {
      d += (v[c + SX] - v[c]) / GW(1, j);
      r += fmax(fabs(v[c]), fabs(v[c + SX])) / GW(1, j);
      outgoing += (fmax(real(0), -v[c]) + fmax(real(0), v[c + SX])) / GW(1, j);
    }
    rate = fmax(rate, fmax(r, outgoing)); dv = fmax(dv, fabs(d));
    mn = fmin(mn, C[c]); mx = fmax(mx, C[c]); flux += delta[c]; g = fmax(g, shear[c]);
    if (!isfinite(C[c]) || !isfinite(d) || !isfinite(shear[c])) rate = real(-1);
    if (rate < real(0)) break;
  }
  int base = 6 * (j + A.n[1] * k);
  rows[base] = mn; rows[base + 1] = mx; rows[base + 2] = dv; rows[base + 3] = rate;
  rows[base + 4] = flux; rows[base + 5] = g;
}
