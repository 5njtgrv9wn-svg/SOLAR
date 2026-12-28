// Kernels of the low-speed flow: ghosts, momentum transport, implicit viscous step, pressure projection.
// Velocities sit on faces: u[c] is the x-velocity on the low x-face of cell c, and so on. Everything else is in cells.
//
// Flags: 0 = fluid cell; otherwise type + 16 * patch. The patch table `pv` has 8 reals per patch:
// velocity x, y, z, volume fraction, pressure, cosine of the contact angle.
#include "../base/kernel.h"
#define T_WALL 1
#define T_SLIP 2
#define T_OPEN 3      // pressure given; the entering fluid is the patch's
#define T_OUTFLOW 4   // pressure given; volume fraction copied from inside
#define T_INFLOW 5
#define T_COPY 6      // periodic image, only in ghost cells
// Args, common part
#define A_PER(d) A.i[d]          // 1: periodic
#define A_2D A.i[3]
#define A_AXI A.i[4]
#define A_M A.i[5]               // length of one row of geo
#define A_D A.i[6]               // component or direction
#define A_E A.i[7]
#define A_K A.i[8]
// Geometry rows, index i + SOLAR_G: per axis d: 0 cell width, 1 centre distance between i-1 and i; row 6: radius of the
// cell centre, row 7: radius of the low x-face (both 1 when not axisymmetric).
#define GW(d, i) geo[(2 * (d)) * A_M + (i) + SOLAR_G]
#define GC(d, i) geo[(2 * (d) + 1) * A_M + (i) + SOLAR_G]
#define RC(i) geo[6 * A_M + (i) + SOLAR_G]
#define RF(i) geo[7 * A_M + (i) + SOLAR_G]
#define STR(d) ((d) == 0 ? 1 : (d) == 1 ? SX : SXY)

FN int ftype(int f) { return f & 15; }
FN bool is_pressure(int f) { return ftype(f) == T_OPEN || ftype(f) == T_OUTFLOW; }
FN bool is_fluid(int f) { return f == 0 || ftype(f) == T_COPY; }
FN bool active_face(int a, int b) { return is_fluid(a) && is_fluid(b); }
FN bool pressure_face(int a, int b) { return (is_fluid(a) && is_pressure(b)) || (is_fluid(b) && is_pressure(a)); }

// ---- ghosts. Threads: the two transverse sizes with ghosts, 2 sides * SOLAR_G layers ----
// A_D side direction, A_E: 0..2 velocity component, 3 volume fraction (mirrored), 4 plain copy of periodic images only
KERNEL(ghosts)(ARGS, OUT(x, 1), INI(fl, 2), IN(pv, 3), POS) {
  int d = A_D, e = A_E, n = A.n[d], g = int(t.z) >> 1, hi = int(t.z) & 1;
  int a[3]; int d1 = d == 0 ? 1 : 0, d2 = d == 2 ? 1 : 2;
  a[d1] = int(t.x) - SOLAR_G; a[d2] = int(t.y) - SOLAR_G;
  int lay = hi ? n + g : -1 - g;
  a[d] = lay; int c = ID(a[0], a[1], a[2]);
  if (A_PER(d) != 0) {
    int s = lay; while (s < 0) s += n; while (s >= n) s -= n;
    a[d] = s; x[c] = x[ID(a[0], a[1], a[2])]; return;
  }
  if (e == 4) return;
  a[d] = hi ? n : -1; int f = fl[ID(a[0], a[1], a[2])], ty = ftype(f), row = 8 * (f >> 4);
  int mir = hi ? n - 1 - g : g;
  if (mir < 0) mir = 0;
  if (mir > n - 1) mir = n - 1;
  if (e == 3) {
    a[d] = hi ? n - 1 : 0; int c1 = ID(a[0], a[1], a[2]);
    a[d] = mir; int cm = ID(a[0], a[1], a[2]);
    x[c] = ty == T_OPEN || ty == T_INFLOW ? pv[row + 3] : ty == T_OUTFLOW ? x[c1] : x[cm];
    return;
  }
  if (e == d) {                                  // normal velocity: face 0 or n is the boundary itself, not a ghost
    if (hi && g == 0) return;
    int b = hi ? n : 0, m = hi ? 2 * n - lay : -lay;
    m = m < 0 ? 0 : m > n ? n : m;
    a[d] = b; int cb = ID(a[0], a[1], a[2]); a[d] = m; int cm = ID(a[0], a[1], a[2]);
    x[c] = ty == T_WALL || ty == T_SLIP || ty == T_INFLOW ? real(2) * x[cb] - x[cm] : x[cb];
    return;
  }
  a[d] = hi ? n - 1 : 0; int c1 = ID(a[0], a[1], a[2]);
  a[d] = mir; int cm = ID(a[0], a[1], a[2]);
  x[c] = ty == T_WALL || ty == T_INFLOW ? real(2) * pv[row + e] - x[cm] : ty == T_SLIP ? x[cm] : x[c1];
}

// Sets the faces that are not solved: closed faces, inflow, faces inside solids. Threads: n + 1 in every direction.
KERNEL(closed_faces)(ARGS, OUT(u, 1), INI(fl, 2), IN(pv, 3), POS) {
  CELL; int s = STR(A_D), a = fl[c - s], b = fl[c];
  if (active_face(a, b) || pressure_face(a, b)) return;
  int f = is_fluid(a) ? b : a;
  u[c] = (is_fluid(a) || is_fluid(b)) && ftype(f) == T_INFLOW ? pv[8 * (f >> 4) + A_D] : real(0);
}

// ---- densities and viscosities ----
// r: 0 rho1, 1 rho2 (fluid 1 has volume fraction 1), 2 mu1, 3 mu2
FN real mix_rho(ARGS_REF A, real C) { return A.r[0] * C + A.r[1] * (real(1) - C); }

// Face mean of the density, weighted with the cell widths so that it is the mass of the staggered cell / its volume.
FN real face_rho(ARGS_REF A, PTR geo, PTR rho, int d, int i, int c) {
  real wl = GW(d, i - 1), wr = GW(d, i);
  return (wl * rho[c - STR(d)] + wr * rho[c]) / (wl + wr);
}

// Explicit forces: u += dt (g - grad p / rho + surface tension). r[4] dt, r[5..7] gravity, r[8] sigma.
// kap holds sigma-free curvature on the face; C the volume fraction.
KERNEL(forces)(ARGS, OUT(u, 1), INI(fl, 2), IN(geo, 3), IN(rho, 4), IN(p, 5), IN(C, 6), IN(kap, 7), IN(pv, 8), POS) {
  CELL; int d = A_D, s = STR(d), a = fl[c - s], b = fl[c], q = d == 0 ? i : d == 1 ? j : k;
  real dt = A.r[4];
  if (active_face(a, b)) {
    real gp = (p[c] - p[c - s] - A.r[8] * kap[c] * (C[c] - C[c - s])) / GC(d, q);
    u[c] += dt * (A.r[5 + d] - gp / face_rho(A, geo, rho, d, q, c));
  } else if (pressure_face(a, b)) {
    bool lo = is_fluid(b); int f = lo ? a : b; int in = lo ? c : c - s;
    real pb = pv[8 * (f >> 4) + 4], h = real(0.5) * GW(d, lo ? q : q - 1);
    u[c] += dt * (A.r[5 + d] - (lo ? p[in] - pb : pb - p[in]) / (h * rho[in]));
  }
}

// ---- momentum transport, one sweep in direction A_E for component A_D ----
// M: mass through the low faces of the cells in direction e during dt (kg), out: new velocity.
// m0, m1: cell mass before and after the sweep; dil: mass added by the one-dimensional divergence term of the sweep.
FN real limited(real um, real u0, real up, real cfl) {   // value at the downstream face of u0; van Leer slope
  real a = u0 - um, b = up - u0, ab = a * b;
  return ab <= real(0) ? u0 : u0 + (real(1) - cfl) * ab / (a + b);
}
// The same face must use the same donor mass from *either* receiving cell.
// A boundary without a donor control volume uses its prescribed value.
FN real transported(PTR u, PTR m0, PTRI fl, PTR pv, int c, int d, int sd, int se, real mass) {
  int up = mass > real(0) ? c - se : c, s = mass > real(0) ? se : -se;
  if (!active_face(fl[up - sd], fl[up])) {
    int f = !is_fluid(fl[up]) ? fl[up] : fl[up - sd];
    return ftype(f) == T_INFLOW ? pv[8 * (f >> 4) + d] : u[up];
  }
  real md = real(0.5) * (m0[up - sd] + m0[up]);
  return limited(u[up - s], u[up], u[up + s], fmin(real(1), fabs(mass) / md));
}
KERNEL(advect)(ARGS, IN(u, 1), OUT(un, 2), INI(fl, 3), IN(M, 4), IN(m0, 5), IN(m1, 6), IN(dil, 7), IN(u0, 8), IN(pv, 9), POS) {
  CELL; int d = A_D, e = A_E, sd = STR(d), se = STR(e);
  un[c] = u[c];
  if (!active_face(fl[c - sd], fl[c])) return;
  real ml = real(0.5) * (M[c - sd] + M[c]);
  real mh = real(0.5) * (M[c - sd + se] + M[c + se]);
  real mn = real(0.5) * (m1[c - sd] + m1[c]);
  real fl_ = transported(u, m0, fl, pv, c, d, sd, se, ml);
  real fh_ = transported(u, m0, fl, pv, c + se, d, sd, se, mh);
  // Written for the change of u, so that a uniform velocity stays exactly uniform.
  real uc = u[c];
  un[c] = uc + (ml * (fl_ - uc) - mh * (fh_ - uc) + real(0.5) * (dil[c - sd] + dil[c]) * (u0[c] - uc)) / mn;
}

// ---- implicit viscous step: (mass/dt) u - div(mu (grad u + grad u^T)) = right side, per component, integral form ----
FN real edge_mu(ARGS_REF A, PTR geo, PTR mu, int c, int d, int e, int qd, int qe) {
  int sd = STR(d), se = STR(e);
  real a = mu[c], b = mu[c - sd], l = mu[c - se], r = mu[c - sd - se];
  if (a <= real(0) || b <= real(0) || l <= real(0) || r <= real(0)) return real(0);
  real dl = GW(d, qd - 1), dr = GW(d, qd), el = GW(e, qe - 1), er = GW(e, qe);
  return (dl + dr) * (el + er) / (er * (dr / a + dl / b) + el * (dr / l + dl / r));
}
// Force on the staggered cell of u_d at c through its low (hi = 0) or high face in direction e, over area, plus the
// share of the diagonal. wall = 1 includes the wall velocities, 0 gives the linear part only.
struct Edge { real f, diag; };
FN Edge edge_force(ARGS_REF A, PTR ud, PTR ue, PTRI fl, PTR geo, PTR mu, PTR pv, int d, int e, int c, int qd, int qe, int hi, real wall) {
  int sd = STR(d), se = STR(e); Edge r; r.f = real(0); r.diag = real(0);
  int o = hi ? c + se : c, qo = hi ? qe + 1 : qe;        // cell whose low d,e edge is this edge
  int nb = hi ? c + se : c - se;                         // neighbouring face of the same component
  int a = fl[nb - sd], b = fl[nb]; real sg = hi ? real(1) : real(-1);
  if (is_fluid(a) && is_fluid(b)) {
    real m = edge_mu(A, geo, mu, o, d, e, qd, qo), g1 = (ud[o] - ud[o - se]) / GC(e, qo), g2 = (ue[o] - ue[o - sd]) / GC(d, qd);
    r.f = sg * m * (g1 + g2); r.diag = m / GC(e, qo); return r;
  }
  int f = is_fluid(a) ? b : a, ty = ftype(f);
  if (ty == T_WALL || ty == T_INFLOW) {
    real m = mu[c] > real(0) && mu[c - sd] > real(0) ? real(2) / (real(1) / mu[c] + real(1) / mu[c - sd]) : real(0);
    real h = (is_fluid(a) || is_fluid(b)) ? GC(e, qo) : real(0.5) * GW(e, qe);
    r.f = m * (wall * pv[8 * (f >> 4) + d] - ud[c]) / h; r.diag = m / h;
  }
  return r;
}
// Rows 0: q = A u (linear part), 1: residual b - A u with b = mass/dt * us, 2: diagonal, 3: inertial RHS.
KERNEL(viscous)(ARGS, IN(u, 1), IN(v, 2), IN(w, 3), IN(us, 4), OUT(q, 5), INI(fl, 6), IN(geo, 7), IN(rho, 8), IN(mu, 9), IN(pv, 10), POS) {
  CELL; int d = A_D, sd = STR(d); int x[3]; x[0] = i; x[1] = j; x[2] = k;
  q[c] = A_K == 2 ? real(1) : real(0);
  if (!active_face(fl[c - sd], fl[c])) return;
  PTR U = d == 0 ? u : d == 1 ? v : w;
  real wall = A_K == 1 ? real(1) : real(0);
  real rad = d == 0 ? RF(i) : RC(i);
  real vol = rad * GC(d, x[d]), diag, f = real(0);
  int e1 = d == 0 ? 1 : 0, e2 = d == 2 ? 1 : 2;
  real h1 = GW(e1, x[e1]), h2 = GW(e2, x[e2]);
  vol *= h1 * h2;
  // normal stress at the centres of the two cells
  real rl = d == 0 ? RC(i - 1) : rad, rh = rad; if (d == 0) rh = RC(i);
  real al = h1 * h2 * rl * real(2) * mu[c - sd] / GW(d, x[d] - 1), ah = h1 * h2 * rh * real(2) * mu[c] / GW(d, x[d]);
  f += ah * (U[c + sd] - U[c]) - al * (U[c] - U[c - sd]); diag = al + ah;
  for (int n = 0; n < 2; n++) {
    int e = n == 0 ? e1 : e2;
    if (A_2D != 0 && e == 1) continue;
    real h = n == 0 ? h2 : h1;                           // width in the third direction
    PTR V = e == 0 ? u : e == 1 ? v : w;
    for (int hi = 0; hi < 2; hi++) {
      real re = e == 0 ? RF(i + hi) : rad;
      real area = re * GC(d, x[d]) * h;
      Edge s = edge_force(A, U, V, fl, geo, mu, pv, d, e, c, x[d], x[e], hi, wall);
      f += area * s.f; diag += area * s.diag;
    }
  }
  if (A_AXI != 0 && d == 0) {                            // hoop stress
    real g = vol * (mu[c] + mu[c - sd]) / (rad * rad);
    f -= g * U[c]; diag += g;
  }
  real m = vol * face_rho(A, geo, rho, d, x[d], c) / A.r[4];
  if (A_K == 3) q[c] = m * us[c];
  else if (A_K == 2) q[c] = m + diag;
  else if (A_K == 1) q[c] = m * (us[c] - U[c]) + f;
  else q[c] = m * U[c] - f;
}
KERNEL(divide)(ARGS, IN(x, 1), IN(y, 2), OUT(z, 3), POS) { CELL; z[c] = x[c] / y[c]; }

// ---- pressure ----
// Face coefficient area / (rho distance). Zero on closed faces. Threads n + 1.
KERNEL(pressure_coef)(ARGS, OUT(ax, 1), INI(fl, 2), IN(geo, 3), IN(rho, 4), POS) {
  CELL; int d = A_D, s = STR(d), a = fl[c - s], b = fl[c]; int x[3]; x[0] = i; x[1] = j; x[2] = k;
  int e1 = d == 0 ? 1 : 0, e2 = d == 2 ? 1 : 2;
  ax[c] = real(0);
  if (x[e1] >= A.n[e1] || x[e2] >= A.n[e2] || (A_2D != 0 && d == 1)) return;
  real area = (d == 0 ? RF(i) : RC(i)) * GW(e1, x[e1]) * GW(e2, x[e2]);
  if (active_face(a, b)) ax[c] = area / (GC(d, x[d]) * face_rho(A, geo, rho, d, x[d], c));
  else if (pressure_face(a, b)) { bool lo = is_fluid(b); ax[c] = area / (real(0.5) * GW(d, lo ? x[d] : x[d] - 1) * rho[lo ? c : c - s]); }
}
// Minus the divergence (volume per second leaving the cell) / dt.
KERNEL(divergence)(ARGS, IN(u, 1), IN(v, 2), IN(w, 3), OUT(f, 4), INI(fl, 5), IN(geo, 6), POS) {
  CELL; f[c] = real(0); if (fl[c] != 0) return;
  real hx = GW(0, i), hy = GW(1, j), hz = GW(2, k);
  real s = hy * hz * (RF(i + 1) * u[c + 1] - RF(i) * u[c]) + RC(i) * hx * hy * (w[c + SXY] - w[c]);
  if (A_2D == 0) s += RC(i) * hx * hz * (v[c + SX] - v[c]);
  f[c] = -s / A.r[4];
}
KERNEL(correct)(ARGS, OUT(u, 1), IN(dp, 2), INI(fl, 3), IN(geo, 4), IN(rho, 5), POS) {
  CELL; int d = A_D, s = STR(d), a = fl[c - s], b = fl[c], q = d == 0 ? i : d == 1 ? j : k;
  if (active_face(a, b)) u[c] -= A.r[4] * (dp[c] - dp[c - s]) / (GC(d, q) * face_rho(A, geo, rho, d, q, c));
  else if (pressure_face(a, b)) {
    bool lo = is_fluid(b); int in = lo ? c : c - s;
    u[c] -= A.r[4] * (lo ? dp[in] : -dp[in]) / (real(0.5) * GW(d, lo ? q : q - 1) * rho[in]);
  }
}
