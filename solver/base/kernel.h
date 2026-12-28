// Lets one kernel source compile as Metal (single precision) and as C++ (single and double).
// A kernel file starts with #include "../base/kernel.h", contains only KERNEL functions and helpers, and never uses
// std::, pointers other than its buffers, recursion or a literal without real(...).
//
//   KERNEL(scale)(ARGS, IN(x, 1), OUT(y, 2), POS) { CELL; y[c] = A.r[0] * x[c]; }
//
// Buffers sit in slots 1, 2, ... in the order of the parameter list; slot 0 holds the constants.
// In C++ the file is included inside a namespace where `real` is float or double (base/device.h, SOLAR_CPU_KERNELS).
#ifndef SOLAR_KERNEL_H
#define SOLAR_KERNEL_H
#define SOLAR_G 3   // ghost layers on every side, also in y for 2-D
#ifdef __METAL_VERSION__
#include <metal_stdlib>
using namespace metal;
typedef float real;
struct Args { int n[3]; int i[9]; real r[20]; };
#define KERNEL(name) kernel void name
#define ARGS constant Args& A [[buffer(0)]]
#define ARGS_REF constant Args&
#define IN(x, s) device const real* x [[buffer(s)]]
#define OUT(x, s) device real* x [[buffer(s)]]
#define INI(x, s) device const int* x [[buffer(s)]]
#define OUTI(x, s) device int* x [[buffer(s)]]
#define POS uint3 t [[thread_position_in_grid]]
#define PTR device const real*      // for helpers that read a field
#define PTRI device const int*
#define FN inline
#define REF(T) thread T&
#define EPS real(1.1920929e-7)
#else
#define KERNEL(name) inline void name
#define ARGS const Args& A
#define ARGS_REF const Args&
#define IN(x, s) const real* x
#define OUT(x, s) real* x
#define INI(x, s) const int* x
#define OUTI(x, s) int* x
#define POS Pos t
#define PTR const real*
#define PTRI const int*
#define FN inline
#define REF(T) T&
#define EPS std::numeric_limits<real>::epsilon()
#endif
// A.n = cells of the grid. Field index of cell (i,j,k), interior from 0; i, j, k in -SOLAR_G ... n + SOLAR_G - 1.
#define SX (A.n[0] + 2 * SOLAR_G)
#define SXY (SX * (A.n[1] + 2 * SOLAR_G))
#define ID(i, j, k) ((i) + SOLAR_G + SX * ((j) + SOLAR_G) + SXY * ((k) + SOLAR_G))
// Thread position to cell. CELL starts at (0,0,0); CELL_FROM starts at (a,a,a).
#define CELL int i = int(t.x), j = int(t.y), k = int(t.z); int c = ID(i, j, k); (void)i; (void)j; (void)k; (void)c
#define CELL_FROM(a) int i = int(t.x) + (a), j = int(t.y) + (a), k = int(t.z) + (a); int c = ID(i, j, k); (void)i; (void)j; (void)k; (void)c
#endif
