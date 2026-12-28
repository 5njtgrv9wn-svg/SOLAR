// Independent check of a grid folder: bin/check <folder>. Shares no code with the writers.
// Exit code 0: all checks passed, 1: a check failed, 2: the files cannot be read.
//
// Checked: file sizes; finite points; every outer cell face covered once by the map file; joins with identical bits;
// periodic sides equal after one constant shift; positive cells; the promises of grid.json (kind, h_min, h_max, cells,
// names); 2-D side faces flat; for uniform and stretched grids: all blocks on one common set of grid lines.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iterator>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using V = std::array<double, 3>;
static V sub(const V& a, const V& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
static double dot(const V& a, const V& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
static V cross(const V& a, const V& b) {
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

struct Block {
  std::array<int, 3> n{};
  std::vector<double> c[3];
  V p(int i, int j, int k) const {
    const size_t m = size_t(i) + size_t(n[0]) * (size_t(j) + size_t(n[1]) * size_t(k));
    return {c[0][m], c[1][m], c[2][m]};
  }
};
struct Side {
  int b = 0, f = 0;
  std::array<int, 4> r{};
};
struct Patch {
  std::string type;
  Side a, z;
  bool swap = false;
  bool paired() const { return type == "ONE_TO_ONE" || type == "PERIODIC"; }
};

static int axis_of(int f) { return f <= 2 ? 2 : f <= 4 ? 0 : 1; }

// Point (u, v) steps from the start of a patch side; a range may run backwards.
static std::array<int, 3> index_of(const Block& b, const Side& s, int u, int v) {
  const int a = axis_of(s.f);
  std::array<int, 3> q{};
  q[size_t(a)] = s.f % 2 ? 0 : b.n[size_t(a)] - 1;
  q[size_t((a + 1) % 3)] = s.r[0] - 1 + (s.r[1] >= s.r[0] ? u : -u);
  q[size_t((a + 2) % 3)] = s.r[2] - 1 + (s.r[3] >= s.r[2] ? v : -v);
  return q;
}

static std::string text_of(const std::string& path) {
  std::ifstream f(path, std::ios::binary);
  if (!f) throw std::runtime_error("cannot open " + path);
  return {std::istreambuf_iterator<char>(f), {}};
}
// The text behind "key": in a flat JSON file, up to the end of the value.
static std::string value(const std::string& js, const std::string& key) {
  size_t q = js.find("\"" + key + "\"");
  if (q == js.npos) throw std::runtime_error("grid.json has no " + key);
  q = js.find_first_not_of(" \t\n", js.find(':', q) + 1);
  const char c = js[q];
  const size_t e = c == '"' ? js.find('"', q + 1) : c == '[' ? js.find(']', q) : js.find_first_of(",}\n", q);
  return c == '"' || c == '[' ? js.substr(q + 1, e - q - 1) : js.substr(q, e - q);
}

struct Report {
  bool ok = true;
  void add(const char* name, bool pass, const std::string& detail) {
    ok = ok && pass;
    std::printf("%-5s%-14s%s\n", pass ? "pass" : "FAIL", name, detail.c_str());
  }
};

static std::vector<Block> read_points(const std::string& path) {
  std::ifstream f(path, std::ios::binary);
  int32_t nb = 0;
  if (!f.read(reinterpret_cast<char*>(&nb), 4) || nb < 1 || nb > 100000) throw std::runtime_error("bad grid.x");
  std::vector<Block> all(static_cast<size_t>(nb));
  for (Block& b : all) {
    int32_t d[3];
    if (!f.read(reinterpret_cast<char*>(d), 12)) throw std::runtime_error("grid.x is too short");
    for (size_t m = 0; m < 3; ++m)
      if ((b.n[m] = d[m]) < 2 || d[m] > 1000000) throw std::runtime_error("bad block size in grid.x");
  }
  for (Block& b : all)
    for (auto& c : b.c) {
      const size_t n = size_t(b.n[0]) * size_t(b.n[1]) * size_t(b.n[2]);
      if (n > 200000000) throw std::runtime_error("block too large");
      c.resize(n);
      if (!f.read(reinterpret_cast<char*>(c.data()), std::streamsize(8 * n)))
        throw std::runtime_error("grid.x is too short");
    }
  if (f.peek() != std::char_traits<char>::eof()) throw std::runtime_error("grid.x is too long");
  return all;
}

static std::vector<Patch> read_map(const std::string& path, const std::vector<Block>& blocks) {
  std::istringstream f(text_of(path));
  std::vector<std::vector<std::string>> rows;
  for (std::string line; std::getline(f, line);) {
    std::istringstream w(line.substr(0, line.find('#')));
    std::vector<std::string> row{std::istream_iterator<std::string>(w), {}};
    if (!row.empty()) rows.push_back(row);
  }
  if (rows.size() < 1 + blocks.size() || std::stoul(rows[0][0]) != blocks.size())
    throw std::runtime_error("grid.nmf: block count");
  for (size_t b = 0; b < blocks.size(); ++b)
    for (size_t m = 0; m < 3; ++m)
      if (rows[b + 1].size() != 4 || std::stoi(rows[b + 1][m + 1]) != blocks[b].n[m])
        throw std::runtime_error("grid.nmf: block sizes");
  static const std::set<std::string> known{"WALL", "SLIP_WALL", "SYMMETRY", "Symmetry-Y", "AXIS",
                                           "OPEN", "INFLOW",    "OUTFLOW",  "PERIODIC",   "ONE_TO_ONE"};
  std::vector<Patch> all;
  for (size_t n = 1 + blocks.size(); n < rows.size(); ++n) {
    const auto& w = rows[n];
    Patch p;
    p.type = w[0];
    if (!known.count(p.type)) throw std::runtime_error("grid.nmf: unknown type " + p.type);
    if (w.size() != (p.paired() ? 14u : 7u)) throw std::runtime_error("grid.nmf: wrong number of columns in " + p.type);
    auto side = [&](size_t at) {
      Side s;
      s.b = std::stoi(w[at]) - 1, s.f = std::stoi(w[at + 1]);
      for (size_t m = 0; m < 4; ++m) s.r[m] = std::stoi(w[at + 2 + m]);
      if (s.b < 0 || s.b >= int(blocks.size()) || s.f < 1 || s.f > 6)
        throw std::runtime_error("grid.nmf: bad block or face");
      for (size_t m = 0; m < 2; ++m) {
        const int most = blocks[size_t(s.b)].n[size_t(axis_of(s.f) + 1 + int(m)) % 3];
        for (size_t e : {2 * m, 2 * m + 1})
          if (s.r[e] < 1 || s.r[e] > most) throw std::runtime_error("grid.nmf: range outside the block");
        if (s.r[2 * m] == s.r[2 * m + 1]) throw std::runtime_error("grid.nmf: empty range");
      }
      return s;
    };
    p.a = side(1);
    if (p.paired()) p.z = side(7), p.swap = w[13] == "TRUE";
    all.push_back(p);
  }
  return all;
}

static std::string num(double v) {
  char s[40];
  std::snprintf(s, sizeof s, "%.6g", v);
  return s;
}

int main(int argc, char** argv) try {
  if (argc != 2) {
    std::fprintf(stderr, "usage: check <grid folder>\n");
    return 2;
  }
  const std::string dir = argv[1], js = text_of(dir + "/grid.json");
  const auto blocks = read_points(dir + "/grid.x");
  const auto patches = read_map(dir + "/grid.nmf", blocks);
  const bool flat = value(js, "dimensions") == "2";
  const std::string kind = value(js, "kind");
  Report out;

  // Points, extent, cells.
  int64_t cells = 0, bad = 0;
  V low{1e300, 1e300, 1e300}, high{-1e300, -1e300, -1e300};
  for (const Block& b : blocks) {
    cells += int64_t(b.n[0] - 1) * (b.n[1] - 1) * (b.n[2] - 1);
    for (size_t d = 0; d < 3; ++d)
      for (double v : b.c[d]) {
        if (!std::isfinite(v)) ++bad;
        low[d] = std::min(low[d], v), high[d] = std::max(high[d], v);
      }
  }
  out.add("finite", bad == 0, std::to_string(bad) + " bad coordinates");
  out.add("cells", std::to_string(cells) == value(js, "cells_total"),
          std::to_string(cells) + " cells in " + std::to_string(blocks.size()) + " block(s)");
  const double size = std::sqrt(dot(sub(high, low), sub(high, low)));

  // Every outer cell face once.
  std::vector<std::array<std::vector<uint8_t>, 7>> cover(blocks.size());
  auto width = [&](int b, int f, int m) { return blocks[size_t(b)].n[size_t(axis_of(f) + 1 + m) % 3] - 1; };
  for (size_t b = 0; b < blocks.size(); ++b)
    for (int f = 1; f <= 6; ++f)
      cover[b][size_t(f)].assign(size_t(width(int(b), f, 0)) * size_t(width(int(b), f, 1)), 0);
  auto mark = [&](const Side& s) {
    const int w = width(s.b, s.f, 0);
    for (int v = std::min(s.r[2], s.r[3]); v < std::max(s.r[2], s.r[3]); ++v)
      for (int u = std::min(s.r[0], s.r[1]); u < std::max(s.r[0], s.r[1]); ++u) {
        uint8_t& c = cover[size_t(s.b)][size_t(s.f)][size_t(u - 1) + size_t(w) * size_t(v - 1)];
        c = uint8_t(std::min(2, c + 1));
      }
  };
  for (const Patch& p : patches) {
    mark(p.a);
    if (p.paired()) mark(p.z);
  }
  int64_t none = 0, twice = 0;
  for (auto& b : cover)
    for (auto& f : b)
      for (uint8_t c : f) none += c == 0, twice += c > 1;
  out.add("covered", !none && !twice,
          std::to_string(none) + " cell faces without a patch, " + std::to_string(twice) + " with two");

  // Joins and periodic sides, and that the cells of the two sides continue each other.
  int64_t apart = 0, pairs = 0, folded = 0;
  double worst = 0;
  for (const Patch& p : patches) {
    if (!p.paired()) continue;
    const Block &A = blocks[size_t(p.a.b)], &Z = blocks[size_t(p.z.b)];
    const int nu = std::abs(p.a.r[1] - p.a.r[0]), nv = std::abs(p.a.r[3] - p.a.r[2]);
    const int mu = std::abs(p.z.r[1] - p.z.r[0]), mv = std::abs(p.z.r[3] - p.z.r[2]);
    if (nu != (p.swap ? mv : mu) || nv != (p.swap ? mu : mv))
      throw std::runtime_error("the sides of a join differ in size");
    auto at = [](const Block& b, std::array<int, 3> q) { return b.p(q[0], q[1], q[2]); };
    auto inner = [&](const Block& b, const Side& s, std::array<int, 3> q) {
      q[size_t(axis_of(s.f))] += s.f % 2 ? 1 : -1;
      return at(b, q);
    };
    auto twin = [&](int u, int v) { return p.swap ? index_of(Z, p.z, v, u) : index_of(Z, p.z, u, v); };
    const V shift = sub(at(Z, twin(0, 0)), at(A, index_of(A, p.a, 0, 0)));
    for (int v = 0; v <= nv; ++v)
      for (int u = 0; u <= nu; ++u) {
        const auto qa = index_of(A, p.a, u, v), qz = twin(u, v);
        const V a = at(A, qa), z = at(Z, qz);
        ++pairs;
        if (p.type == "ONE_TO_ONE") {
          apart += a != z;
        } else {
          const V d = sub(sub(z, a), shift);
          const double e = std::sqrt(dot(d, d));
          worst = std::max(worst, e);
          apart += e > 1e-12 * size;
        }
        folded += dot(sub(inner(A, p.a, qa), a), sub(inner(Z, p.z, qz), z)) >= 0;
      }
    if (p.type == "PERIODIC" && dot(shift, shift) == 0) ++apart;
  }
  out.add("joins", !apart && !folded,
          std::to_string(pairs) + " point pairs, " + std::to_string(apart) + " apart, " + std::to_string(folded) +
              " with both cells on one side; periodic sides within " + num(worst) + " m");

  // Cell volumes at every corner, and edge lengths.
  int64_t negative = 0;
  double shortest = 1e300, longest = 0;
  for (const Block& b : blocks)
    for (int k = 0; k + 1 < b.n[2]; ++k)
      for (int j = 0; j + 1 < b.n[1]; ++j)
        for (int i = 0; i + 1 < b.n[0]; ++i) {
          V p[8];
          for (int c = 0; c < 8; ++c) p[c] = b.p(i + (c & 1), j + (c >> 1 & 1), k + (c >> 2));
          bool good = true;
          for (int c = 0; c < 8; ++c) {
            const V e[3] = {sub(p[c ^ 1], p[c]), sub(p[c ^ 2], p[c]), sub(p[c ^ 4], p[c])};
            const int odd = ((c & 1) + (c >> 1 & 1) + (c >> 2)) % 2;
            good = good && (odd ? -1 : 1) * dot(e[0], cross(e[1], e[2])) > 0;
            for (int m = 0; m < 3; ++m) {
              if (flat && m == 1) continue;
              const double l = std::sqrt(dot(e[m], e[m]));
              shortest = std::min(shortest, l), longest = std::max(longest, l);
            }
          }
          negative += !good;
        }
  out.add("volumes", negative == 0, std::to_string(negative) + " cells folded or empty");
  const double h0 = std::stod(value(js, "h_min")), h1 = std::stod(value(js, "h_max"));
  out.add("cell size", std::abs(shortest - h0) <= 1e-9 * size && std::abs(longest - h1) <= 1e-9 * size,
          num(shortest) + " to " + num(longest) + " m, grid.json says " + num(h0) + " to " + num(h1));

  // Kind.
  if (kind == "uniform" || kind == "stretched") {
    int64_t crooked = 0;
    std::array<std::set<double>, 3> lines;
    for (const Block& b : blocks) {
      for (size_t d = 0; d < 3; ++d)
        for (int m = 0; m < b.n[d]; ++m) lines[d].insert(b.p(d == 0 ? m : 0, d == 1 ? m : 0, d == 2 ? m : 0)[d]);
      for (int k = 0; k < b.n[2]; ++k)
        for (int j = 0; j < b.n[1]; ++j)
          for (int i = 0; i < b.n[0]; ++i)
            crooked += b.p(i, j, k) != V{b.p(i, 0, 0)[0], b.p(0, j, 0)[1], b.p(0, 0, k)[2]};
    }
    out.add("straight", crooked == 0, std::to_string(crooked) + " points off the straight lines along x, y and z");
    // A block that skips a line of the common set has its own spacing.
    int64_t skipped = 0;
    double jump = 1;
    for (const Block& b : blocks)
      for (size_t d = 0; d < 3; ++d)
        for (int m = 0; m + 1 < b.n[d]; ++m) {
          auto at = [&](int q) { return b.p(d == 0 ? q : 0, d == 1 ? q : 0, d == 2 ? q : 0)[d]; };
          skipped += *std::next(lines[d].find(at(m))) != at(m + 1);
        }
    for (size_t d = 0; d < 3; ++d) {
      const std::vector<double> x(lines[d].begin(), lines[d].end());
      for (size_t m = 0; m + 2 < x.size(); ++m) {
        const double a = x[m + 1] - x[m], c = x[m + 2] - x[m + 1];
        jump = std::max({jump, a / c, c / a});
      }
    }
    out.add("common lines", skipped == 0,
            std::to_string(skipped) + " cells wider than the spacing of the common lines");
    const double even = longest / shortest - 1;
    if (kind == "uniform")
      out.add("uniform", even < 1e-9, "longest edge longer than shortest by the share " + num(even));
    else
      std::printf("     %-14slargest ratio of neighbouring cells %.4f\n", "growth", jump);
  } else {
    out.add("kind", kind == "curvilinear", kind);
  }

  // 2-D grids: one cell in y, with flat side faces.
  if (flat) {
    int64_t off = 0;
    for (const Block& b : blocks) {
      off += b.n[1] != 2;
      for (int k = 0; k < b.n[2]; ++k)
        for (int i = 0; i < b.n[0]; ++i) {
          const V a = b.p(i, 0, k), c = b.p(i, b.n[1] - 1, k);
          off += a[1] != 0 || std::abs(c[1] - h0) > 1e-9 * size || a[0] != c[0] || a[2] != c[2];
        }
    }
    out.add("thin", off == 0, std::to_string(off) + " points off the two side planes of the 2-D grid");
  }

  // Names, one per boundary line.
  const std::string names = value(js, "names");
  const int64_t given = std::count(names.begin(), names.end(), '"') / 2;
  int64_t wanted = 0;
  double off_axis = 0;
  for (const Patch& p : patches) {
    wanted += !p.paired();
    if (p.type == "AXIS")
      for (int v = 0; v <= std::abs(p.a.r[3] - p.a.r[2]); ++v)
        for (int u = 0; u <= std::abs(p.a.r[1] - p.a.r[0]); ++u) {
          const auto q = index_of(blocks[size_t(p.a.b)], p.a, u, v);
          off_axis = std::max(off_axis, std::abs(blocks[size_t(p.a.b)].p(q[0], q[1], q[2])[0]));
        }
  }
  out.add("names", given == wanted, std::to_string(given) + " names for " + std::to_string(wanted) + " boundary lines");
  if (off_axis > 0) out.add("axis", false, "AXIS points up to " + num(off_axis) + " m away from x = 0");
  std::printf("%s  %s, %lld cells, %s\n", out.ok ? "PASSED" : "FAILED", dir.c_str(), (long long)cells, kind.c_str());
  return out.ok ? 0 : 1;
} catch (const std::exception& e) {
  std::printf("FAILED  %s\n", e.what());
  return 2;
}
