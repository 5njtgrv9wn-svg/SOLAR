// Points on a line from a wanted cell size that varies along it.
//
// Every request ("cells of size h at this end", "cells of size h between a and b") gives a size that grows with the
// distance d from the place, h + (growth - 1) d, so neighbouring cells differ by about the factor growth. The size
// used is the smallest of all requests and of one common upper size. The upper size is found by bisection, so that the
// line holds exactly the wanted number of cells.
#pragma once
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

namespace solar {
struct Fine {
  double from, to, size;  // cells of this size between from and to (from == to: at one point)
};

// Equal cells. Every point is computed on its own, so blocks that share it get the same bits.
inline std::vector<double> even_points(double start, double length, int cells) {
  std::vector<double> x(size_t(cells) + 1);
  for (int i = 0; i <= cells; ++i) x[size_t(i)] = start + length * (double(i) / cells);
  return x;
}

inline std::vector<double> graded_points(double start, double length, int cells, const std::vector<Fine>& fine,
                                         double growth) {
  const int m = 200000;  // samples for the integral of 1 / size
  const double ds = length / m;
  auto size_at = [&](double x, double most) {
    double h = most;
    for (const Fine& f : fine) {
      const double d = x < f.from ? f.from - x : x > f.to ? x - f.to : 0;
      h = std::min(h, f.size + (growth - 1) * d);
    }
    return h;
  };
  auto count = [&](double most, std::vector<double>* sum) {
    double n = 0;
    if (sum) sum->assign(1, 0.0);
    for (int s = 0; s < m; ++s) {
      n += ds / size_at(start + (s + 0.5) * ds, most);
      if (sum) sum->push_back(n);
    }
    return n;
  };
  const double least = count(1e300, nullptr);
  if (least > cells)
    throw std::runtime_error("too few cells for the requested sizes: " + std::to_string(cells) + ", at least " +
                             std::to_string(int(std::ceil(least))) + " are needed with this growth");
  double low = length / cells * 1e-6, high = 1e3 * length;
  for (int it = 0; it < 200; ++it) {
    const double mid = std::sqrt(low * high);
    (count(mid, nullptr) > cells ? low : high) = mid;
    if (high / low < 1 + 1e-14) break;
  }
  std::vector<double> sum;
  const double total = count(high, &sum);
  std::vector<double> x(size_t(cells) + 1);
  x.front() = start;
  x.back() = start + length;
  size_t s = 0;
  for (int i = 1; i < cells; ++i) {
    const double want = total * i / cells;
    while (sum[s + 1] < want) ++s;
    x[size_t(i)] = start + ds * (double(s) + (want - sum[s]) / (sum[s + 1] - sum[s]));
  }
  return x;
}
}  // namespace solar
