// Geometric two-fluid VOF, shared by C++ and Metal. Include after flow.h.
// C is the volume fraction of fluid 1, with normal pointing OUT of fluid 1.
// The plane is represented in a donor cell with edges scaled to [0,1].
// See docs/research/{01-interface,06-surface-tension}.md for derivations and limits.
#include "../base/kernel.h"

struct VofVec { real v[3]; };
struct VofCell { int q[3]; };

FN real vof_unit(real a) { return fmin(real(1), fmax(real(0), a)); }
FN real vof_sq(real a) { return a * a; }
FN real vof_sgn(real a) { return a < real(0) ? real(-1) : real(1); }

// Area of the unit square below a*x + b*z = p, and its radial first moment
// about x = 1/2. beta = signed cell width / centre radius, zero in Cartesian.
// Fold large cuts to the small side to avoid subtracting nearly equal squares.
FN real vof_square(real a, real b, real p, real beta) {
  if (p <= real(0)) return real(0);
  if (p >= a + b) return real(1);
  bool flip = p > real(.5) * (a + b);
  real t = flip ? (a + b) - p : p;
  real area, moment;
  if (t < fmin(a, b)) {
    area = real(.5) * (t / a) * (t / b);
    moment = area * (t / a / real(3) - real(.5));
  } else if (b >= a) {
    area = (t - real(.5) * a) / b;
    moment = -a / b / real(12);
  } else {
    area = (t - real(.5) * b) / a;
    moment = real(.5) * (area * (area - real(1)) + vof_sq(b / a) / real(12));
  }
  return vof_unit((flip ? real(1) - area : area) + beta * moment);
}

// Integral from -infinity to p of the square cut area, 0 <= a <= b.
// The two-dimensional and one-dimensional limits require no tolerance.
FN real vof_primitive(real a, real b, real p) {
  if (p <= real(0)) return real(0);
  real mid = real(.5) * (a + b);
  if (p >= a + b) return p - mid;
  real t = p <= mid ? p : a + b - p;
  real h = t < a ? (t / a) * (t / b) * t / real(6)
                 : (real(.5) * t * (t - a) + a * a / real(6)) / b;
  return h + fmax(real(0), p - mid);
}

// Cartesian volume from an integral along the largest component. Reflections
// have made each plane coefficient nonnegative. Also handles a radial 2-D cut.
FN real vof_cut(VofVec n, real p, real beta) {
  real x = n.v[0], y = n.v[1], z = n.v[2];
  if (y == real(0)) return vof_square(x, z, p, beta);
  if (x == real(0)) return vof_square(y, z, p, real(0));
  if (z == real(0)) return vof_square(x, y, p, real(0));
  real a = fmin(x, fmin(y, z)), b = fmax(fmin(x, y), fmin(fmax(x, y), z)), l = fmax(x, fmax(y, z));
  real sum = a + b + l;
  bool flip = p > real(.5) * sum;
  real t = flip ? sum - p : p;
  real f = (vof_primitive(a, b, t) - vof_primitive(a, b, t - l)) / l;
  return vof_unit(flip ? real(1) - f : f);
}

FN real vof_intercept(VofVec n, real C, real beta) {
  real x = n.v[0], y = n.v[1], z = n.v[2];
  if (y == real(0) && beta == real(0)) {
    real a = fmin(x, z), b = fmax(x, z), f = fmin(C, real(1) - C);
    real p = real(2) * b * f < a ? sqrt(real(2) * a * b * f) : b * f + real(.5) * a;
    return C <= real(.5) ? p : (x + z) - p;
  }
  // Monotone inversion, independent of very small or vanishing components.
  real lo = real(0), hi = x + y + z;
  for (int m = 0; m < (sizeof(real) == 4 ? 28 : 57); ++m) {
    real p = real(.5) * (lo + hi);
    if (p == lo || p == hi) break;
    if (vof_cut(n, p, beta) < C) lo = p;
    else hi = p;
  }
  return real(.5) * (lo + hi);
}

// w is |Q|/V, the volume fraction swept across one face. In a radial sweep
// solve for the physical width first. beta is unsigned before reflection.
FN real vof_swept(VofVec n, real C, real w, int d, bool high, real beta) {
  if (C <= real(0) || C >= real(1) || w >= real(1) || w <= real(0)) return C;
  bool reverse = n.v[d] < real(0);
  real br = beta * vof_sgn(n.v[0]);
  real norm = fabs(n.v[0]) + fabs(n.v[1]) + fabs(n.v[2]);
  if (norm == real(0)) return C;
  for (int a = 0; a < 3; ++a) n.v[a] = fabs(n.v[a]) / norm;
  real p = vof_intercept(n, C, br), f = w;
  if (d == 0 && beta != real(0)) {
    real b = high ? beta : -beta, l = real(1) + real(.5) * b;
    f = real(2) * w / (l + sqrt(fmax(real(0), l * l - real(2) * b * w)));
    br *= f / (real(1) + real(.5) * b * (real(1) - f));
  }
  if (high != reverse) p -= n.v[d] * (real(1) - f);
  n.v[d] *= f;
  real v = vof_cut(n, p, br);
  // Neither phase can export more than its inventory in the whole donor.
  return vof_unit(fmin(C / w, fmax(real(1) - (real(1) - C) / w, v)));
}

// Smoothed centred gradient (transverse [1,2,1] weights). Ignore blocked
// differences and never read solid interiors. Used to choose a graph axis,
// and as the normal when a column crosses more than one interface.
FN VofVec vof_gradient(ARGS_REF A, PTR C, PTRI fl, PTR geo, int c, VofCell cell) {
  VofVec n;
  for (int d = 0; d < 3; ++d) {
    n.v[d] = real(0);
    if (A_2D && d == 1) continue;
    int e = d == 0 ? 2 : 0, f = 3 - d - e, s = STR(d), q = cell.q[d], u = A_2D ? 0 : 1;
    real sum = real(0), weight = real(0);
    for (int r = -u; r <= u; ++r) for (int l = -1; l <= 1; ++l) {
      int o = c + l * STR(e) + r * STR(f);
      if (!is_fluid(fl[o])) continue;
      int a = is_fluid(fl[o - s]) ? 1 : 0, b = is_fluid(fl[o + s]) ? 1 : 0;
      if (!a && !b) continue;
      real w = real((r == 0 ? 2 : 1) * (l == 0 ? 2 : 1));
      sum += w * (C[o - a * s] - C[o + b * s]);
      weight += w * (real(a) * GC(d, q) + real(b) * GC(d, q + 1));
    }
    if (weight > real(0)) n.v[d] = sum / weight;
  }
  return n;
}

// Oriented column height relative to the cell centre. The outward normal's
// d-component has sign sg, hence the physical surface is at sg*height.
// Terminate at a pure cell on each side to exclude unrelated interfaces.
FN bool vof_height(ARGS_REF A, PTR C, PTRI fl, PTR geo, int c, int d, int q, real sg, REF(real) height) {
  if (!is_fluid(fl[c])) return false;
  bool radial = A_AXI && d == 0;
  real h = GW(d, q), r = radial ? RC(q) : real(1);
  real value = (C[c] - real(.5)) * h;
  if (radial) value += sg * h * (h / r) / real(8);
  for (int dir = -1; dir <= 1; dir += 2) {
    real full = sg * real(dir) < real(0) ? real(1) : real(0);
    bool ok = false;
    for (int l = 1; l <= 5; ++l) {
      int i = q + dir * l, o = c + dir * l * STR(d);
      if (i < -SOLAR_G || i >= A.n[d] + SOLAR_G || !is_fluid(fl[o])) break;
      real v = C[o] - full;
      value += v * GW(d, i) * (radial ? RC(i) / r : real(1));
      if (fabs(v) <= real(8) * EPS) { ok = true; break; }
    }
    if (!ok) return false;
  }
  if (radial) {
    real arg = real(1) + real(2) * sg * value / r;
    if (arg <= real(0)) return false;
    value = real(2) * value / (real(1) + sqrt(arg));
  }
  height = value;
  return true;
}

// Derivatives at a column centre from averages in three adjacent columns.
// Fit a quadratic using exact first and second moments on stretched grids,
// also for columns averaged with the cylindrical measure r dr.
struct VofDiff { real slope, second; };
FN VofDiff vof_diff(ARGS_REF A, PTR geo, int e, int q, real hm, real h, real hp,
                    bool mirror_m = false, bool mirror_p = false) {
  real dm = GC(e, q), dp = GC(e, q + 1);
  real vm = vof_sq(GW(e, q - 1)) / real(12), vc = vof_sq(GW(e, q)) / real(12), vp = vof_sq(GW(e, q + 1)) / real(12);
  if (mirror_m) { dm = GW(e, q); vm = vc; }
  if (mirror_p) { dp = GW(e, q); vp = vc; }
  real am = -dm, ap = dp, bm = dm * dm + vm - vc, bp = dp * dp + vp - vc;
  if (A_AXI && e == 0) {
    // Reflect the physical averaging measure at solid walls. A fictitious
    // annular cell outside the domain can have a zero centre radius.
    real cc = vc / RC(q);
    real cm = mirror_m ? -cc : vm / (RC(q) - dm);
    real cp = mirror_p ? -cc : vp / (RC(q) + dp);
    am += cm - cc; ap += cp - cc; bm -= real(2) * dm * cm; bp += real(2) * dp * cp;
  }
  real det = ap * bm - am * bp;
  VofDiff out;
  out.slope = ((hp - h) * bm - (hm - h) * bp) / det;
  out.second = real(2) * (ap * (hm - h) - am * (hp - h)) / det;
  return out;
}

// Refine meridional graph curvature using the axisymmetric volume measure.
// Each branch uses three neighbouring columns. The transport normal remains
// the ordinary height-function estimate, independent of this correction.
FN bool vof_axis_graph(ARGS_REF A, PTR geo, VofCell cell, int d, real sg, real hm, real h, real hp,
                       real a, real second, bool axis, REF(real) result) {
  int i = cell.q[0], j = cell.q[2];
  real r = RC(i);
  if (d == 0) {
    // Radial heights encode mean squared radii. Fit section area over z
    // before taking the square root. Offsets avoid subtracting r^2 twice.
    real um = sg * hm + real(.5) * hm * hm / r;
    real uc = sg * h  + real(.5) * h  * h  / r;
    real up = sg * hp + real(.5) * hp * hp / r;
    VofDiff diff = vof_diff(A, geo, 2, j, um, uc, up);
    real center = uc - diff.second * vof_sq(GW(2,j)) / real(24);
    real rr = r * (r + real(2) * center);
    if (rr < vof_sq(GW(0,i))) return false;
    real radius = sqrt(rr), slope = r * diff.slope / radius;
    real d2 = (r * diff.second - slope * slope) / radius;
    real inv = real(1) / sqrt(real(1) + slope * slope);
    result = sg * (inv / radius - d2 * inv * inv * inv);
    return true;
  }

  // Axial columns contain r-weighted mean heights. Approximate the local
  // truncation error of the quadratic fit by integrating its osculating arc.
  real inv = real(1) / sqrt(real(1) + a * a);
  real sine = a * inv, k = second * inv * inv * inv;
  real height[3];
  for (int t = -1; t <= 1; ++t) {
    bool mirror = t < 0 && axis;
    real mid = mirror ? -real(2)*r : (t < 0 ? -GC(0,i) : (t > 0 ? GC(0,i+1) : real(0)));
    real width = GW(0, mirror ? i : i+t);
    real avg = real(0);
    for (int n = -1; n <= 1; ++n) {
      real x = mid + real(n) * real(.3872983346207417) * width;
      real s = sine + k * x;
      if (fabs(s) >= real(.95)) return false; // near-vertical arc
      real dy = x * (sine + s) / (inv + sqrt(real(1) - s*s));
      avg += (n == 0 ? real(8) : real(5)) * dy * ((r + x)/(r + mid));
    }
    height[t+1] = avg / real(18);
  }
  VofDiff estimate = vof_diff(A, geo, 0, i, height[0], height[1], height[2], axis, false);
  real slope = real(2)*a - estimate.slope;
  real d2 = real(2)*second - estimate.second;
  inv = real(1) / sqrt(real(1) + slope * slope);
  result = -d2 * inv * inv * inv - slope * inv / r;
  return true;
}

FN bool vof_wall(int flag) { return ftype(flag) == T_WALL || ftype(flag) == T_SLIP; }
FN real vof_cos(PTR pv, int flag) { return fmin(real(1), fmax(real(-1), pv[8 * (flag >> 4) + 5])); }

// An adjacent wall supplies n.inward = cos(theta) measured through fluid 1.
// For oriented heights the ghost value is h + dx*cot(theta)*sqrt(1+h_t^2).
// A wall-normal graph cannot impose the angle, so try a tangent graph.
struct VofGraph { VofVec n; real k; };
FN bool vof_graph(ARGS_REF A, PTR C, PTRI fl, PTR geo, PTR pv, int c, VofCell cell,
                  int d, real sg, bool curve, REF(VofGraph) out) {
  int e = d == 0 ? 2 : 0, f = 3 - d - e, s = STR(e), t = STR(f), q = cell.q[d];
  real h, hm[2], hp[2], slope[2], second[2];
  if (!vof_height(A, C, fl, geo, c, d, q, sg, h)) return false;
  int dims = A_2D ? 1 : 2;
  bool wall[2];
  for (int l = 0; l < 2; ++l) {
    wall[l] = false; slope[l] = real(0); second[l] = real(0);
    if (l >= dims) continue;
    int a = l ? f : e, b = STR(a);
    wall[l] = vof_wall(fl[c - b]) || vof_wall(fl[c + b]);
    bool m = vof_wall(fl[c - b]) || vof_height(A, C, fl, geo, c - b, d, q, sg, hm[l]);
    bool p = vof_wall(fl[c + b]) || vof_height(A, C, fl, geo, c + b, d, q, sg, hp[l]);
    if (!m || !p) return false;
    if (!wall[l]) {
      VofDiff diff = vof_diff(A, geo, a, cell.q[a], hm[l], h, hp[l]);
      slope[l] = diff.slope; second[l] = diff.second;
    }
  }
  for (int l = 0; l < dims; ++l) if (wall[l]) {
    int a = l ? f : e, b = STR(a), i = cell.q[a];
    for (int k = -1; k <= 1; k += 2) if (vof_wall(fl[c + k * b])) {
      real co = vof_cos(pv, fl[c + k * b]);
      real cot = co / sqrt(fmax(real(1e-8), real(1) - co * co));
      real span = GW(a, i);
      if (A_AXI && a == 0) span -= real(k) * vof_sq(span) / (real(6) * RC(i));
      real val = h + span * cot * sqrt(real(1) + vof_sq(slope[1 - l]));
      if (k < 0) hm[l] = val;
      else hp[l] = val;
    }
    VofDiff diff = vof_diff(A, geo, a, i, hm[l], h, hp[l], vof_wall(fl[c - b]), vof_wall(fl[c + b]));
    slope[l] = diff.slope; second[l] = diff.second;
  }
  real a = slope[0], b = slope[1];
  if (fabs(a) > real(3) || fabs(b) > real(3)) return false;
  out.n.v[d] = sg; out.n.v[e] = -a; out.n.v[f] = -b;
  if (!curve) return true;
  if (A_AXI) {
    bool axis = d == 2 && RF(cell.q[0]) == real(0) && vof_wall(fl[c-s]) && !vof_wall(fl[c+s]);
    if ((!wall[0] || axis) &&
        vof_axis_graph(A, geo, cell, d, sg, hm[0], h, hp[0], a, second[0], axis, out.k)) return true;
  }
  real mixed = real(0);
  if (!A_2D && !wall[0] && !wall[1]) {
    real mm, mp, pm, pp;
    bool diag = vof_height(A, C, fl, geo, c - s - t, d, q, sg, mm) &&
                vof_height(A, C, fl, geo, c + s + t, d, q, sg, pp);
    bool anti = vof_height(A, C, fl, geo, c - s + t, d, q, sg, mp) &&
                vof_height(A, C, fl, geo, c + s - t, d, q, sg, pm);
    int i = cell.q[e], j = cell.q[f];
    real left = GC(e, i), right = GC(e, i + 1), down = GC(f, j), up = GC(f, j + 1);
    if (diag && anti) {
      mixed = ((pp - mp) - (pm - mm)) / ((left + right) * (down + up));
      // Smooth each second derivative across, never along, its stencil.
      second[0] = real(.75) * second[0] + real(.125) * (vof_diff(A, geo, e, i, mm, hm[1], pm).second
                                                     + vof_diff(A, geo, e, i, mp, hp[1], pp).second);
      second[1] = real(.75) * second[1] + real(.125) * (vof_diff(A, geo, f, j, mm, hm[0], mp).second
                                                     + vof_diff(A, geo, f, j, pm, hp[0], pp).second);
    } else if (diag) {
      // A steep interface may leave one corner column. Average the two
      // quadrant estimates on the other diagonal instead of losing the graph.
      mixed = real(.5) * ((mm - hm[0] - hm[1] + h) / (left * down) + (pp - hp[0] - hp[1] + h) / (right * up));
    } else if (anti) {
      mixed = -real(.5) * ((mp - hm[0] - hp[1] + h) / (left * up) + (pm - hp[0] - hm[1] + h) / (right * down));
    } else return false;
  }
  real inv = real(1) / sqrt(real(1) + a * a + b * b);
  out.k = -((real(1) + b * b) * second[0] + (real(1) + a * a) * second[1] - real(2) * a * b * mixed) * inv * inv * inv;
  if (A_AXI) {
    real radius = RC(cell.q[0]) + (d == 0 ? sg * h : real(0));
    out.k += out.n.v[0] * inv / fmax(radius, real(.25) * GW(0, cell.q[0]));
  }
  return true;
}

// Rotate a nonzero tangential gradient to the imposed contact angle. Leave
// a film parallel to the wall alone. The symmetry axis is not a contact line.
FN VofVec vof_contact(ARGS_REF A, PTRI fl, PTR geo, PTR pv, int c, VofCell cell, VofVec n) {
  for (int d = 0; d < 3; ++d) {
    if (A_2D && d == 1) continue;
    for (int dir = -1; dir <= 1; dir += 2) {
      int flag = fl[c + dir * STR(d)];
      if (!vof_wall(flag) || (A_AXI && d == 0 && dir < 0 && RF(cell.q[0]) == real(0))) continue;
      int e = d == 0 ? 2 : 0, f = 3 - d - e;
      real t = sqrt(vof_sq(n.v[e]) + vof_sq(n.v[f]));
      if (t > real(0)) {
        real co = vof_cos(pv, flag);
        n.v[d] = -real(dir) * co * t / sqrt(fmax(real(1e-8), real(1) - co * co));
      }
    }
  }
  return n;
}

FN VofVec vof_normalize(VofVec n) {
  real norm = sqrt(vof_sq(n.v[0]) + vof_sq(n.v[1]) + vof_sq(n.v[2]));
  if (norm > real(0)) for (int d = 0; d < 3; ++d) n.v[d] /= norm;
  return n;
}

// When none of the graphs closes, take the divergence of the normalized
// smoothed gradient. Mirror the normal at a wall about the prescribed value.
FN real vof_div_normal(ARGS_REF A, PTR C, PTRI fl, PTR geo, PTR pv, int c, VofCell cell, VofVec n) {
  real k = real(0);
  n = vof_normalize(n);
  for (int d = 0; d < 3; ++d) {
    if (A_2D && d == 1) continue;
    int q = cell.q[d];
    real delta = real(0);
    for (int dir = -1; dir <= 1; dir += 2) {
      int o = c + dir * STR(d);
      real value = n.v[d];
      if (is_fluid(fl[o])) {
        VofCell nb = cell; nb.q[d] += dir;
        VofVec v = vof_gradient(A, C, fl, geo, o, nb);
        if (fabs(v.v[0]) + fabs(v.v[1]) + fabs(v.v[2]) > real(0)) value = vof_normalize(v).v[d];
      } else if (vof_wall(fl[o])) {
        value = -real(2 * dir) * vof_cos(pv, fl[o]) - n.v[d];
      }
      delta += real(dir) * value;
    }
    k += delta / (GC(d, q) + GC(d, q + 1));
  }
  if (A_AXI) k += n.v[0] / RC(cell.q[0]);
  return k;
}

FN VofGraph vof_reconstruct(ARGS_REF A, PTR C, PTRI fl, PTR geo, PTR pv, int c, VofCell cell, bool curve) {
  VofVec n = vof_gradient(A, C, fl, geo, c, cell);
  VofGraph result;
  result.k = real(0);
  VofVec rank = n;
  for (int l = 0; l < 3; ++l) {
    int d = fabs(rank.v[0]) >= fabs(rank.v[2]) ? 0 : 2;
    if (fabs(rank.v[1]) > fabs(rank.v[d])) d = 1;
    if (rank.v[d] == real(0)) break;
    rank.v[d] = real(0);
    if (vof_graph(A, C, fl, geo, pv, c, cell, d, vof_sgn(n.v[d]), curve, result)) {
      if (!curve) result.n = vof_contact(A, fl, geo, pv, c, cell, result.n);
      return result;
    }
  }
  result.n = vof_contact(A, fl, geo, pv, c, cell, n);
  if (curve) {
    // On a steep or marginal cut, full columns may exist one cell away.
    // Extrapolate only from adjacent cuts with a compatible orientation.
    real sum = real(0), weight = real(0);
    for (int e = 0; e < 3; ++e) {
      if (A_2D && e == 1) continue;
      for (int dir = -1; dir <= 1; dir += 2) {
        int o = c + dir * STR(e);
        if (!is_fluid(fl[o]) || C[o] <= real(0) || C[o] >= real(1)) continue;
        VofCell nb = cell; nb.q[e] += dir;
        VofVec v = vof_gradient(A, C, fl, geo, o, nb);
        if (v.v[0]*n.v[0] + v.v[1]*n.v[1] + v.v[2]*n.v[2] <= real(0)) continue;
        int d = fabs(v.v[0]) >= fabs(v.v[2]) ? 0 : 2;
        if (fabs(v.v[1]) > fabs(v.v[d])) d = 1;
        VofGraph g;
        if (vof_graph(A, C, fl, geo, pv, o, nb, d, vof_sgn(v.v[d]), true, g)) {
          real w = C[o] * (real(1) - C[o]);
          sum += w * g.k; weight += w;
        }
      }
    }
    result.k = weight > real(0) ? sum / weight : vof_div_normal(A, C, fl, geo, pv, c, cell, n);
  }
  return result;
}

// Signed volume through a low face. Use the identical products for both
// fluxes and the split divergence to preserve either pure state exactly.
FN real vof_volume(ARGS_REF A, PTR geo, VofCell cell) {
  return ((GW(0, cell.q[0]) * GW(1, cell.q[1])) * GW(2, cell.q[2])) * RC(cell.q[0]);
}
FN real vof_Q(ARGS_REF A, PTR geo, VofCell cell, int d, real u) {
  int e = d == 0 ? 2 : 0, f = 3 - d - e;
  real area = GW(e, cell.q[e]) * GW(f, cell.q[f]) * (d == 0 ? RF(cell.q[0]) : RC(cell.q[0]));
  return area * (u * A.r[4]);
}

// Sweep in A_D. u is the projected face velocity frozen for the entire time
// step. F is signed fluid-1 volume, M signed total mass. Threads n + 1.
KERNEL(vof_flux)(ARGS, IN(C, 1), IN(u, 2), INI(fl, 3), IN(geo, 4), IN(pv, 5), OUT(F, 6), OUT(M, 7), POS) {
  CELL;
  int d = A_D, s = STR(d);
  F[c] = real(0); M[c] = real(0);
  if ((d != 0 && i >= A.n[0]) || (d != 1 && j >= A.n[1]) || (d != 2 && k >= A.n[2]) || (A_2D && d == 1)) return;
  if (u[c] == real(0) || vof_wall(fl[c - s]) || vof_wall(fl[c]) || (!is_fluid(fl[c - s]) && !is_fluid(fl[c]))) return;
  VofCell cell = {{i, j, k}};
  real Q = vof_Q(A, geo, cell, d, u[c]);
  if (Q == real(0)) return;
  bool high = Q > real(0);
  int o = high ? c - s : c;
  cell.q[d] -= high ? 1 : 0;
  real v;
  if (!is_fluid(fl[o])) {
    v = ftype(fl[o]) == T_OUTFLOW ? C[high ? c : c - s] : pv[8 * (fl[o] >> 4) + 3];
  } else {
    if (ftype(fl[o]) == T_COPY) {
      int shift = high ? A.n[d] : -A.n[d];
      o += shift * s; cell.q[d] += shift;
    }
    v = C[o];
    if (v > real(0) && v < real(1)) {
      VofVec n = vof_reconstruct(A, C, fl, geo, pv, o, cell, false).n;
      for (int a = 0; a < 3; ++a) n.v[a] *= GW(a, cell.q[a]);
      real beta = A_AXI ? GW(0, cell.q[0]) / RC(cell.q[0]) : real(0);
      v = vof_swept(n, v, fabs(Q) / vof_volume(A, geo, cell), d, high, beta);
    }
  }
  F[c] = Q * v;
  M[c] = Q * mix_rho(A, v);
}

// Weymouth-Yue. C0 is frozen at the start of all directional sweeps. For
// C0 >= 1/2 advect the complementary volume, retaining the same signed F.
// Return cell masses and the matching mass source for staggered momentum.
KERNEL(vof_update)(ARGS, IN(C, 1), IN(C0, 2), IN(u, 3), INI(fl, 4), IN(geo, 5), IN(F, 6),
                   OUT(Cn, 7), OUT(m0, 8), OUT(m1, 9), OUT(dil, 10), POS) {
  CELL;
  if (fl[c] != 0) {
    Cn[c] = C[c]; m0[c] = real(0); m1[c] = real(0); dil[c] = real(0);
    return;
  }
  int d = A_D, s = STR(d);
  VofCell cell = {{i, j, k}};
  real V = vof_volume(A, geo, cell), lo = vof_Q(A, geo, cell, d, u[c]);
  cell.q[d]++;
  real hi = vof_Q(A, geo, cell, d, u[c + s]);
  bool full = C0[c] >= real(.5);
  real dl = full ? F[c] - lo : F[c], dh = full ? F[c + s] - hi : F[c + s];
  real v = vof_unit(C[c] + (dl - dh) / V);
  Cn[c] = v;
  m0[c] = V * mix_rho(A, C[c]); m1[c] = V * mix_rho(A, v);
  dil[c] = (full ? A.r[0] : A.r[1]) * (hi - lo);
}

// Include a sharp jump coincident with a face. Other pure cells do not
// supply curvature. Positive curvature corresponds to a drop of fluid 1.
FN bool vof_mixed(real v) { return v > real(0) && v < real(1); }
KERNEL(vof_curvature)(ARGS, IN(C, 1), INI(fl, 2), IN(geo, 3), IN(pv, 4), OUT(K, 5), POS) {
  CELL;
  K[c] = real(0);
  if (fl[c] != 0) return;
  bool cut = vof_mixed(C[c]);
  for (int a = 0; a < 3 && !cut; ++a) {
    if (A_2D && a == 1) continue;
    int s = STR(a);
    cut = (is_fluid(fl[c - s]) && fabs(C[c] - C[c - s]) == real(1)) ||
          (is_fluid(fl[c + s]) && fabs(C[c] - C[c + s]) == real(1));
  }
  if (!cut) return;
  VofCell cell = {{i, j, k}};
  real kappa = vof_reconstruct(A, C, fl, geo, pv, c, cell, true).k;
  real h = fmin(GW(0, i), GW(2, k));
  if (!A_2D) h = fmin(h, GW(1, j));
  real limit = (A_2D && !A_AXI ? real(1) : real(2)) / h;
  K[c] = fmin(limit, fmax(-limit, kappa));
}

// K needs periodic ghost copies. sigma*kap*delta(C) enters the same face
// difference as delta(p) in forces(). No spatial filtering of delta(C).
KERNEL(vof_face)(ARGS, IN(C, 1), INI(fl, 2), IN(geo, 3), IN(K, 4), OUT(kap, 5), POS) {
  CELL;
  int d = A_D, s = STR(d);
  kap[c] = real(0);
  if ((d != 0 && i >= A.n[0]) || (d != 1 && j >= A.n[1]) || (d != 2 && k >= A.n[2]) || (A_2D && d == 1)) return;
  if (!active_face(fl[c - s], fl[c]) || C[c - s] == C[c]) return;
  bool a = vof_mixed(C[c - s]), b = vof_mixed(C[c]);
  if (a != b) kap[c] = a ? K[c - s] : K[c];
  else {
    int q = d == 0 ? i : d == 1 ? j : k;
    real t0 = GW(d, q - 1) / (GW(d, q - 1) + GW(d, q));
    kap[c] = K[c - s] + t0 * (K[c] - K[c - s]);
  }
}
