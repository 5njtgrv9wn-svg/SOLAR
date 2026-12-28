// Kernels for vectors and for the multigrid pressure solver. Coefficients ax, ay, az sit on low faces, dg is their sum.
#include "../base/kernel.h"
FN real nb_sum(ARGS_REF A, PTR x, PTR ax, PTR ay, PTR az, int c, int i, int j, int k) {
  int sy = SX, sz = SXY;
  int xm = i == 0 && A.i[0] != 0 ? c + A.n[0] - 1 : c - 1, xp = i == A.n[0] - 1 && A.i[0] != 0 ? c - A.n[0] + 1 : c + 1;
  int ym = j == 0 && A.i[1] != 0 ? c + (A.n[1] - 1) * sy : c - sy, yp = j == A.n[1] - 1 && A.i[1] != 0 ? c - (A.n[1] - 1) * sy : c + sy;
  int zm = k == 0 && A.i[2] != 0 ? c + (A.n[2] - 1) * sz : c - sz, zp = k == A.n[2] - 1 && A.i[2] != 0 ? c - (A.n[2] - 1) * sz : c + sz;
  real xc = x[c];                                        // differences first: this keeps the round-off small
  return ax[c] * (x[xm] - xc) + ax[c + 1] * (x[xp] - xc) + ay[c] * (x[ym] - xc) + ay[c + sy] * (x[yp] - xc)
       + az[c] * (x[zm] - xc) + az[c + sz] * (x[zp] - xc);
}
KERNEL(mg_diag)(ARGS, IN(ax, 1), IN(ay, 2), IN(az, 3), OUT(dg, 4), POS) {
  CELL; dg[c] = ax[c] + ax[c + 1] + ay[c] + ay[c + SX] + az[c] + az[c + SXY];
}
// i[6]: colour
KERNEL(mg_smooth)(ARGS, OUT(x, 1), IN(f, 2), IN(ax, 3), IN(ay, 4), IN(az, 5), IN(dg, 6), POS) {
  int j = int(t.y), k = int(t.z), i = 2 * int(t.x) + ((j + k + A.i[6]) & 1);
  if (i >= A.n[0]) return;
  int c = ID(i, j, k);
  if (dg[c] > real(0)) x[c] += (nb_sum(A, x, ax, ay, az, c, i, j, k) + f[c]) / dg[c];
}
// An odd periodic extent makes red-black in-place updates unsafe.
KERNEL(mg_jacobi)(ARGS, IN(x, 1), IN(f, 2), IN(ax, 3), IN(ay, 4), IN(az, 5), IN(dg, 6), OUT(z, 7), POS) {
  CELL;
  z[c] = dg[c] > real(0) ? x[c] + (real(2)/real(3)) * (nb_sum(A, x, ax, ay, az, c, i, j, k) + f[c]) / dg[c] : real(0);
}
KERNEL(mg_residual)(ARGS, IN(x, 1), IN(f, 2), IN(ax, 3), IN(ay, 4), IN(az, 5), OUT(r, 6), POS) {
  CELL; r[c] = f[c] + nb_sum(A, x, ax, ay, az, c, i, j, k);
}
KERNEL(mg_apply)(ARGS, IN(x, 1), IN(ax, 2), IN(ay, 3), IN(az, 4), OUT(q, 5), POS) {
  CELL; q[c] = -nb_sum(A, x, ax, ay, az, c, i, j, k);
}
// Coarse kernels. A.n: coarse size; i[6..8]: 2 if the direction is halved, else 1.
#define FSX (A.n[0] * A.i[6] + 2 * SOLAR_G)
#define FSXY (FSX * (A.n[1] * A.i[7] + 2 * SOLAR_G))
#define FID(i, j, k) ((i) + SOLAR_G + FSX * ((j) + SOLAR_G) + FSXY * ((k) + SOLAR_G))
KERNEL(mg_restrict)(ARGS, IN(r, 1), OUT(fc, 2), OUT(xc, 3), POS) {
  CELL; real s = real(0);
  for (int q = 0; q < A.i[8]; q++) for (int p = 0; p < A.i[7]; p++) for (int o = 0; o < A.i[6]; o++)
    s += r[FID(i * A.i[6] + o, j * A.i[7] + p, k * A.i[8] + q)];
  fc[c] = s; xc[c] = real(0);
}
KERNEL(mg_coarse_coef)(ARGS, IN(a, 1), OUT(b, 2), POS) {   // i[5]: direction; the distance grows with the halving
  CELL; int d = A.i[5]; real s = real(0);
  int e0 = d == 0 ? 1 : A.i[6], e1 = d == 1 ? 1 : A.i[7], e2 = d == 2 ? 1 : A.i[8];
  b[c] = s;
  if ((d != 0 && i >= A.n[0]) || (d != 1 && j >= A.n[1]) || (d != 2 && k >= A.n[2])) return;
  for (int q = 0; q < e2; q++) for (int p = 0; p < e1; p++) for (int o = 0; o < e0; o++)
    s += a[FID(i * A.i[6] + o, j * A.i[7] + p, k * A.i[8] + q)];
  b[c] = s / real(A.i[6 + d]);
}
KERNEL(mg_prolong)(ARGS, IN(xc, 1), OUT(x, 2), POS) {      // threads: fine cells
  int i = int(t.x), j = int(t.y), k = int(t.z);
  x[FID(i, j, k)] += xc[ID(i / A.i[6], j / A.i[7], k / A.i[8])];
}
KERNEL(set)(ARGS, OUT(x, 1), POS) { CELL; x[c] = A.r[0]; }
KERNEL(set_all)(ARGS, OUT(x, 1), POS) { x[int(t.x)] = A.r[0]; }
KERNEL(copy)(ARGS, IN(x, 1), OUT(y, 2), POS) { CELL; y[c] = x[c]; }
KERNEL(copy_all)(ARGS, IN(x, 1), OUT(y, 2), POS) { (void)A; y[int(t.x)] = x[int(t.x)]; }
KERNEL(scale_all)(ARGS, IN(x, 1), OUT(y, 2), POS) { y[int(t.x)] = A.r[0] * x[int(t.x)]; }
KERNEL(axpy)(ARGS, OUT(x, 1), IN(y, 2), POS) { CELL; x[c] += A.r[0] * y[c]; }
KERNEL(xpay)(ARGS, OUT(x, 1), IN(y, 2), POS) { CELL; x[c] = y[c] + A.r[0] * x[c]; }
// One sum per row, compensated; the host adds the rows in double. Threads: ny, nz.  i[6]: offset of the first row.
KERNEL(dot_rows)(ARGS, IN(x, 1), IN(y, 2), OUT(o, 3), POS) {
  int j = int(t.x), k = int(t.y); real s = real(0), e = real(0);
  for (int i = 0; i < A.n[0]; i++) { int c = ID(i, j, k); real v = x[c] * y[c] - e, u = s + v; e = (u - s) - v; s = u; }
  o[A.i[6] + j + A.n[1] * k] = s;
}
KERNEL(sum_rows)(ARGS, IN(x, 1), OUT(o, 2), POS) {
  int j = int(t.x), k = int(t.y); real s = real(0), e = real(0);
  for (int i = 0; i < A.n[0]; i++) { int c = ID(i, j, k); real v = x[c] - e, u = s + v; e = (u - s) - v; s = u; }
  o[A.i[6] + j + A.n[1] * k] = s;
}
KERNEL(max_rows)(ARGS, IN(x, 1), OUT(o, 2), POS) {
  int j = int(t.x), k = int(t.y); real s = real(0);
  for (int i = 0; i < A.n[0]; i++) s = fmax(s, fabs(x[ID(i, j, k)]));
  o[A.i[6] + j + A.n[1] * k] = s;
}
KERNEL(shift_fluid)(ARGS, OUT(x, 1), INI(fl, 2), POS) { CELL; if (fl[c] == 0) x[c] += A.r[0]; }
