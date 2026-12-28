// Multi-block structured grids and their files. See ../FORMAT.md.
//
// Blocks hold points, i fastest, then j, then k. Block and point numbers in patches start at 1, as in the files.
#pragma once
#include <bit>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace solar {
static_assert(std::endian::native == std::endian::little, "grid files are little-endian");

struct Point {
  double x = 0, y = 0, z = 0;
};

struct Block {
  int ni = 0, nj = 0, nk = 0;  // points
  std::vector<Point> p;
  Block() = default;
  Block(int i, int j, int k) : ni(i), nj(j), nk(k), p(size_t(i) * size_t(j) * size_t(k)) {}
  Point& at(int i, int j, int k) { return p[size_t(i) + size_t(ni) * (size_t(j) + size_t(nj) * size_t(k))]; }
  int64_t cells() const { return int64_t(ni - 1) * (nj - 1) * (nk - 1); }
};

// Faces of the neutral map file. The two running directions of a face are, in this order:
// k faces (i, j); i faces (j, k); j faces (k, i).
enum Face { KMIN = 1, KMAX = 2, IMIN = 3, IMAX = 4, JMIN = 5, JMAX = 6 };

struct Side {
  int block = 1, face = KMIN, s1 = 1, e1 = 1, s2 = 1, e2 = 1;
};

struct Patch {
  std::string type;  // see FORMAT.md
  Side a, b;         // b: only for ONE_TO_ONE and PERIODIC
  bool swap = false;
  std::string name;  // only for boundaries, that is, neither ONE_TO_ONE nor PERIODIC
  bool paired() const { return type == "ONE_TO_ONE" || type == "PERIODIC"; }
};

struct Grid {
  std::string geometry, level;
  std::vector<Block> blocks;
  std::vector<Patch> patches;
};

// PLOT3D: number of blocks, then ni nj nk of every block (int32), then per block all x, all y, all z (float64).
inline void write_points(const Grid& g, const std::string& path) {
  std::ofstream f(path, std::ios::binary);
  auto put = [&](const void* d, size_t n) { f.write(static_cast<const char*>(d), std::streamsize(n)); };
  const int32_t nb = int32_t(g.blocks.size());
  put(&nb, 4);
  for (const Block& b : g.blocks) {
    const int32_t d[3] = {b.ni, b.nj, b.nk};
    put(d, 12);
  }
  std::vector<double> line;
  for (const Block& b : g.blocks)
    for (double Point::* c : {&Point::x, &Point::y, &Point::z}) {
      line.resize(b.p.size());
      for (size_t n = 0; n < b.p.size(); ++n) line[n] = b.p[n].*c + 0.0;  // + 0.0 turns -0 into +0
      put(line.data(), 8 * line.size());
    }
  f.close();
  if (!f) throw std::runtime_error("write failed: " + path);
}

inline void write_map(const Grid& g, const std::string& path) {
  std::ofstream f(path);
  f << "# Neutral map file, " << g.geometry << ' ' << g.level << "\n# Block IDIM JDIM KDIM\n"
    << g.blocks.size() << "\n\n";
  for (size_t n = 0; n < g.blocks.size(); ++n)
    f << n + 1 << ' ' << g.blocks[n].ni << ' ' << g.blocks[n].nj << ' ' << g.blocks[n].nk << '\n';
  f << "\n# Type B1 F1 S1 E1 S2 E2 [B2 F2 S1 E1 S2 E2 Swap]\n";
  auto side = [&](const Side& s) {
    f << ' ' << s.block << ' ' << s.face << ' ' << s.s1 << ' ' << s.e1 << ' ' << s.s2 << ' ' << s.e2;
  };
  for (const Patch& p : g.patches) {
    f << p.type;
    side(p.a);
    if (p.paired()) {
      side(p.b);
      f << (p.swap ? " TRUE" : " FALSE");
    }
    f << '\n';
  }
  f.close();
  if (!f) throw std::runtime_error("write failed: " + path);
}
}  // namespace solar
