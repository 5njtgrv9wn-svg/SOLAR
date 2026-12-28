// Boxes with straight orthogonal grid lines, in one or more blocks, 2-D or 3-D.
//
// i runs along x, j along y, k along z. A 2-D box lies in the x-z plane and is one cell thick in y.
// Without --fine or --at all cells of a direction are equal; if they are also equal between directions, the grid is
// "uniform". All coordinates of a direction come from one list, so blocks join with identical bits.
#include <array>
#include <cstdio>
#include <iostream>
#include <map>
#include <set>
#include <sstream>

#include "gridfile.hpp"
#include "spacing.hpp"
using namespace solar;

static const char* kUsage =
    R"(usage: box <geometry> <level> <grids folder> --size LX [LY] LZ --cells NX [NY] NZ [options]

Lengths in metres. Two numbers after --size give a 2-D box in the x-z plane, three give a 3-D box.
<level> is coarse, medium, fine or all. --cells is for coarse; medium has 2 and fine 4 times as many per direction.

  --origin X [Y] Z          lowest corner (default 0)
  --blocks BX [BY] BZ       number of blocks per direction (default 1)
  --solid X0:X1[,Y0:Y1],Z0:Z1[=NAME]
                            leave out this part of the box, for steps and obstacles; its faces are WALL, named
                            NAME (default solid). Its edges must lie on grid lines, in directions of equal cells
  --side SIDE=TYPE[:NAME]   SIDE: xmin xmax ymin ymax zmin zmax
                            TYPE: WALL SLIP_WALL SYMMETRY AXIS OPEN INFLOW OUTFLOW PERIODIC
                            default: WALL, named left right front back bottom top
                            PERIODIC on one side sets the opposite side too
  --at SIDE=H               cells of size H at this side
  --fine AXIS=A:B:H         cells of size H from A to B along x, y or z
  --growth G                target ratio of neighbouring cells with --at and --fine (default 1.1)
  --ratio R                 cells per direction of medium against coarse and fine against medium (default 2)
  --any-count               allow counts that are not divisible by 16
  --max-cells N             refuse larger grids (default 4999999)

H is for coarse and shrinks with the level.
Example, a rising bubble tank: box tank_1x2 all grids --size 1 2 --cells 48 96 --side xmin=SLIP_WALL --side xmax=SLIP_WALL
)";

struct Boundary {
  std::string type = "WALL", name;
};
struct Solid {
  std::array<double, 3> from{}, to{};
  std::string name = "solid";
};
struct Options {
  std::string geometry, level, root, command;
  int dims = 0;
  std::array<double, 3> size{}, origin{};
  std::array<int, 3> cells{1, 1, 1}, blocks{1, 1, 1};
  std::array<Boundary, 6> side{
      {{"WALL", "left"}, {"WALL", "right"}, {"WALL", "front"}, {"WALL", "back"}, {"WALL", "bottom"}, {"WALL", "top"}}};
  std::array<double, 6> at{};               // wanted cell size at a side, 0 for none
  std::array<std::vector<Fine>, 3> fine{};  // wanted cell sizes inside
  std::vector<Solid> solids;
  double growth = 1.1;
  int ratio = 2;
  bool any_count = false;
  int64_t most = 4999999;
};

static double number(const std::string& s) {
  size_t used = 0;
  double v = 0;
  try {
    v = std::stod(s, &used);
  } catch (const std::exception&) {
    used = 0;
  }
  if (used == 0 || used != s.size() || !std::isfinite(v)) throw std::runtime_error("not a number: " + s);
  return v;
}
static int whole(const std::string& s) {
  const double v = number(s);
  if (v != std::floor(v) || v < 1 || v > 1e9) throw std::runtime_error("not a positive whole number: " + s);
  return int(v);
}
static int side_index(const std::string& s) {
  static const std::map<std::string, int> all{{"xmin", 0}, {"xmax", 1}, {"ymin", 2},
                                              {"ymax", 3}, {"zmin", 4}, {"zmax", 5}};
  auto it = all.find(s);
  if (it == all.end()) throw std::runtime_error("unknown side " + s);
  return it->second;
}
static std::pair<std::string, std::string> split(const std::string& s, char c) {
  const size_t e = s.find(c);
  if (e == s.npos) return {s, ""};
  return {s.substr(0, e), s.substr(e + 1)};
}

static Options read_options(int argc, char** argv) {
  Options o;
  std::vector<std::string> w(argv + 1, argv + argc);
  if (w.size() < 3) throw std::runtime_error("");
  o.geometry = w[0], o.level = w[1], o.root = w[2];
  o.command = "box";
  for (size_t n = 0; n < w.size(); ++n)
    if (n != 2) o.command += " " + w[n];  // without the folder
  size_t n = 3;
  auto word = [&]() -> std::string {
    if (n >= w.size()) throw std::runtime_error("value missing after " + w.back());
    return w[n++];
  };
  // The numbers up to the next option: 2 for a 2-D box (x, z), 3 for a 3-D box.
  auto list = [&](const std::string& name) {
    std::vector<std::string> v;
    while (n < w.size() && w[n].rfind("--", 0) != 0) v.push_back(w[n++]);
    if (v.size() < 2 || v.size() > 3) throw std::runtime_error(name + " needs 2 or 3 numbers");
    if (o.dims && o.dims != int(v.size())) throw std::runtime_error("2 numbers in one option and 3 in another");
    o.dims = int(v.size());
    if (v.size() == 2) v.insert(v.begin() + 1, "1");
    return v;
  };
  bool have_size = false, have_cells = false;
  std::set<int> given;
  while (n < w.size()) {
    const std::string name = word();
    if (name == "--size") {
      const auto v = list(name);
      for (size_t d = 0; d < 3; ++d) o.size[d] = number(v[d]);
      have_size = true;
    } else if (name == "--origin") {
      auto v = list(name);
      if (o.dims == 2) v[1] = "0";
      for (size_t d = 0; d < 3; ++d) o.origin[d] = number(v[d]);
    } else if (name == "--cells" || name == "--blocks") {
      const auto v = list(name);
      for (size_t d = 0; d < 3; ++d) (name == "--cells" ? o.cells : o.blocks)[d] = whole(v[d]);
      have_cells = have_cells || name == "--cells";
    } else if (name == "--side") {
      const auto [s, rest] = split(word(), '=');
      const auto [type, label] = split(rest, ':');
      static const std::set<std::string> known{"WALL", "SLIP_WALL", "SYMMETRY", "AXIS",
                                               "OPEN", "INFLOW",    "OUTFLOW",  "PERIODIC"};
      if (!known.count(type)) throw std::runtime_error("unknown boundary type " + type);
      const int q = side_index(s);
      Boundary& b = o.side[size_t(q)];
      b.type = type;
      if (!label.empty()) b.name = label;
      if (b.name.find_first_of("\"\\ \t") != std::string::npos) throw std::runtime_error("bad name " + b.name);
      given.insert(q);
      if (type == "PERIODIC") {
        if (given.count(q ^ 1) && o.side[size_t(q ^ 1)].type != "PERIODIC")
          throw std::runtime_error("the side opposite " + s + " must be PERIODIC too");
        o.side[size_t(q ^ 1)].type = type;
        given.insert(q ^ 1);
      } else if (o.side[size_t(q ^ 1)].type == "PERIODIC") {
        throw std::runtime_error("the side opposite " + s + " is PERIODIC");
      }
    } else if (name == "--at") {
      const auto [s, h] = split(word(), '=');
      o.at[size_t(side_index(s))] = number(h);
      if (!(number(h) > 0)) throw std::runtime_error("bad cell size " + h);
    } else if (name == "--fine") {
      const auto [axis, rest] = split(word(), '=');
      const auto [a, rest2] = split(rest, ':');
      const auto [b, h] = split(rest2, ':');
      if (axis != "x" && axis != "y" && axis != "z") throw std::runtime_error("unknown axis " + axis);
      const Fine f{number(a), number(b), number(h)};
      if (!(f.from <= f.to && f.size > 0)) throw std::runtime_error("bad --fine range");
      o.fine[size_t(axis[0] - 'x')].push_back(f);
    } else if (name == "--solid") {
      const auto [box, label] = split(word(), '=');
      Solid q;
      if (!label.empty()) q.name = label;
      if (q.name.find_first_of("\"\\ \t") != std::string::npos) throw std::runtime_error("bad name " + q.name);
      std::vector<std::string> part;
      for (std::string rest = box; !rest.empty();) {
        const auto [a, b] = split(rest, ',');
        part.push_back(a);
        rest = b;
      }
      if (part.size() < 2 || part.size() > 3 || (o.dims && o.dims != int(part.size())))
        throw std::runtime_error("bad --solid " + box);
      o.dims = int(part.size());
      for (size_t m = 0; m < part.size(); ++m) {
        const size_t d = part.size() == 2 ? 2 * m : m;
        const auto [a, b] = split(part[m], ':');
        q.from[d] = number(a), q.to[d] = number(b);
        if (!(q.from[d] < q.to[d])) throw std::runtime_error("bad --solid " + box);
      }
      o.solids.push_back(q);
    } else if (name == "--growth") {
      o.growth = number(word());
      if (!(o.growth > 1 && o.growth <= 2)) throw std::runtime_error("--growth must be above 1 and at most 2");
    } else if (name == "--ratio") {
      o.ratio = whole(word());
    } else if (name == "--any-count") {
      o.any_count = true;
    } else if (name == "--max-cells") {
      o.most = int64_t(whole(word()));
    } else {
      throw std::runtime_error("unknown option " + name);
    }
  }
  if (!have_size || !have_cells) throw std::runtime_error("--size and --cells are needed");
  for (double l : o.size)
    if (!(l > 0)) throw std::runtime_error("lengths must be positive");
  if (o.dims == 2) {
    if (given.count(2) || given.count(3) || o.at[2] > 0 || o.at[3] > 0 || !o.fine[1].empty())
      throw std::runtime_error("y has no sides and no spacing in a 2-D box");
    o.side[2].type = o.side[3].type = "Symmetry-Y";
  }
  for (size_t q = 0; q < 6; ++q)
    if (o.side[q].type == "AXIS" && (q != 0 || o.origin[0] != 0 || o.dims != 2))
      throw std::runtime_error("AXIS is only for xmin of a 2-D box that starts at x = 0");
  return o;
}

// Builds and writes one level. factor: cells per direction against coarse.
static void make(const Options& o, const std::string& level, int factor) {
  std::array<std::vector<double>, 3> x;
  std::array<bool, 3> even{true, true, true};
  std::array<int, 3> n{};
  std::array<std::vector<int>, 3> cuts;  // grid lines on which blocks end, first and last included
  for (size_t d : {size_t(0), size_t(2), size_t(1)}) {
    const bool thin = d == 1 && o.dims == 2;
    n[d] = thin ? 1 : o.cells[d] * factor;
    if (n[d] % o.blocks[d]) throw std::runtime_error("the cells cannot be shared out evenly over the blocks");
    const int per = n[d] / o.blocks[d];
    // With solids the blocks are cut at their edges, and only the whole box can be held to this rule.
    if (!thin && (o.solids.empty() ? per : n[d]) % 16 && !o.any_count)
      throw std::runtime_error(std::to_string(o.solids.empty() ? per : n[d]) + " cells along " + "xyz"[d] +
                               (o.solids.empty() ? " in each block" : "") +
                               ", not divisible by 16 (--any-count allows it)");
    for (int b = 0; b <= o.blocks[d]; ++b) cuts[d].push_back(b * per);
    std::vector<Fine> fine;
    for (Fine f : o.fine[d]) fine.push_back({f.from, f.to, f.size / factor});
    const double end = o.origin[d] + o.size[d];
    if (o.at[2 * d] > 0) fine.push_back({o.origin[d], o.origin[d], o.at[2 * d] / factor});
    if (o.at[2 * d + 1] > 0) fine.push_back({end, end, o.at[2 * d + 1] / factor});
    even[d] = fine.empty();
    // The growth between neighbours falls with the level, so that all levels have the same shape.
    if (thin) continue;
    x[d] = even[d] ? even_points(o.origin[d], o.size[d], n[d])
                   : graded_points(o.origin[d], o.size[d], n[d], fine, 1 + (o.growth - 1) / factor);
  }
  // Grid lines of the solids, and more cuts there.
  std::vector<std::array<std::array<int, 2>, 3>> holes;
  for (const Solid& q : o.solids) {
    std::array<std::array<int, 2>, 3> hole{{{0, 1}, {0, 1}, {0, 1}}};
    for (size_t d = 0; d < 3; ++d) {
      if (d == 1 && o.dims == 2) continue;
      if (!even[d]) throw std::runtime_error(std::string("--solid needs equal cells along ") + "xyz"[d]);
      for (size_t e : {size_t(0), size_t(1)}) {
        const double at = ((e ? q.to : q.from)[d] - o.origin[d]) / o.size[d] * n[d], line = std::round(at);
        if (line < 0 || line > n[d]) throw std::runtime_error("the solid " + q.name + " reaches out of the box");
        if (std::abs(at - line) > 1e-6)
          throw std::runtime_error("the solid " + q.name + " does not end on a grid line along " + "xyz"[d]);
        hole[d][e] = int(line);
        cuts[d].push_back(int(line));
      }
    }
    holes.push_back(hole);
  }
  for (auto& c : cuts) std::sort(c.begin(), c.end()), c.erase(std::unique(c.begin(), c.end()), c.end());
  double low = 1e300, high = 0;
  auto span = [&](size_t d) {
    // A large origin can make coordinate rounding observable even on a
    // nominally uniform line. Use measured extremes in that case.
    const double nominal = o.size[d] / n[d];
    double smallest = 1e300, largest = 0;
    for (size_t i = 0; i + 1 < x[d].size(); ++i) {
      const double step = x[d][i + 1] - x[d][i];
      if (!(step > 0 && std::isfinite(step)))
        throw std::runtime_error("unresolvable grid spacing, check the origin and lengths");
      smallest = std::min(smallest, step);
      largest = std::max(largest, step);
    }
    if (even[d] && std::max(std::abs(smallest/nominal-1),std::abs(largest/nominal-1)) < 5e-13)
      smallest = largest = nominal;
    low = std::min(low, smallest);
    high = std::max(high, largest);
  };
  span(0), span(2);
  if (o.dims == 2)
    x[1] = {0.0, low};
  else
    span(1);
  const bool uniform = even[0] && even[1] && even[2] && high / low < 1 + 1e-12;
  std::vector<std::array<int, 3>> place;           // blocks that exist, as intervals between cuts
  std::map<std::array<int, 3>, int> number_of;     // their numbers, from 1
  std::map<std::array<int, 3>, std::string> gone;  // left out, with the name of the solid
  int64_t total = 0;
  for (int c = 0; c + 1 < int(cuts[2].size()); ++c)
    for (int b = 0; b + 1 < int(cuts[1].size()); ++b)
      for (int a = 0; a + 1 < int(cuts[0].size()); ++a) {
        const std::array<int, 3> at{a, b, c};
        for (size_t h = 0; h < holes.size(); ++h) {
          bool in = true;
          for (size_t d = 0; d < 3; ++d)
            in = in && cuts[d][size_t(at[d])] >= holes[h][d][0] && cuts[d][size_t(at[d]) + 1] <= holes[h][d][1];
          if (in) gone.emplace(at, o.solids[h].name);
        }
        if (gone.count(at)) continue;
        place.push_back(at);
        number_of[at] = int(place.size());
        int64_t cells = 1;
        for (size_t d = 0; d < 3; ++d) cells *= cuts[d][size_t(at[d]) + 1] - cuts[d][size_t(at[d])];
        total += cells;
      }
  if (place.empty()) throw std::runtime_error("nothing is left of the box");
  if (total > o.most)
    throw std::runtime_error(std::to_string(total) + " cells, above the limit of " + std::to_string(o.most));

  Grid g;
  g.geometry = o.geometry, g.level = level;
  auto cells_of = [&](const std::array<int, 3>& at, size_t d) {
    return cuts[d][size_t(at[d]) + 1] - cuts[d][size_t(at[d])];
  };
  for (const auto& at : place) {
    Block b(cells_of(at, 0) + 1, cells_of(at, 1) + 1, cells_of(at, 2) + 1);
    const size_t i0 = size_t(cuts[0][size_t(at[0])]), j0 = size_t(cuts[1][size_t(at[1])]),
                 k0 = size_t(cuts[2][size_t(at[2])]);
    for (int k = 0; k < b.nk; ++k)
      for (int j = 0; j < b.nj; ++j)
        for (int i = 0; i < b.ni; ++i)
          b.at(i, j, k) = {x[0][i0 + size_t(i)], x[1][j0 + size_t(j)], x[2][k0 + size_t(k)]};
    g.blocks.push_back(std::move(b));
  }
  // Whole faces only. First and second running direction: see Face.
  static const int face[3][2] = {{IMIN, IMAX}, {JMIN, JMAX}, {KMIN, KMAX}};
  auto side = [&](const std::array<int, 3>& at, size_t d, int end) {
    return Side{number_of.at(at), face[d][end], 1, cells_of(at, (d + 1) % 3) + 1, 1, cells_of(at, (d + 2) % 3) + 1};
  };
  std::vector<Patch> joins, wraps, bounds;
  for (const auto& at : place)
    for (size_t d = 0; d < 3; ++d) {
      const int last = int(cuts[d].size()) - 2;
      for (int end : {0, 1}) {
        auto next = at;
        next[d] += end ? 1 : -1;
        if (at[d] != (end ? last : 0)) {  // a neighbour, or a solid
          if (gone.count(next))
            bounds.push_back({"WALL", side(at, d, end), {}, false, gone[next]});
          else if (end)
            joins.push_back({"ONE_TO_ONE", side(at, d, 1), side(next, d, 0), false, ""});
          continue;
        }
        const Boundary& s = o.side[2 * d + size_t(end)];
        if (s.type != "PERIODIC") {
          bounds.push_back({s.type, side(at, d, end), {}, false, s.name});
          continue;
        }
        auto far = at;
        far[d] = end ? 0 : last;
        if (gone.count(far)) throw std::runtime_error("a solid touches only one of two periodic sides");
        if (!end) wraps.push_back({s.type, side(at, d, 0), side(far, d, 1), false, ""});
      }
    }
  for (auto* v : {&bounds, &wraps, &joins}) g.patches.insert(g.patches.end(), v->begin(), v->end());

  const std::string dir = o.root + "/" + o.geometry + "/" + level;
  std::filesystem::create_directories(dir);
  std::filesystem::remove(dir + "/grid.json");  // written last: a folder with grid.json is complete
  write_points(g, dir + "/grid.x");
  write_map(g, dir + "/grid.nmf");
  std::ostringstream f;
  f.precision(17);
  f << "{\n  \"geometry\": \"" << o.geometry << "\",\n  \"level\": \"" << level << "\",\n  \"dimensions\": " << o.dims
    << ",\n  \"kind\": \"" << (uniform ? "uniform" : "stretched") << "\",\n  \"h_min\": " << low
    << ",\n  \"h_max\": " << high << ",\n  \"cells_total\": " << total << ",\n  \"cells_per_block\": [";
  for (size_t b = 0; b < g.blocks.size(); ++b) f << (b ? ", " : "") << g.blocks[b].cells();
  f << "],\n  \"names\": [";
  bool first = true;
  for (const Patch& p : g.patches)
    if (!p.paired()) f << (first ? "" : ", ") << '"' << p.name << '"', first = false;
  f << "],\n  \"command\": \"" << o.command << "\"\n}\n";
  std::ofstream out(dir + "/grid.json");
  out << f.str();
  out.close();
  if (!out) throw std::runtime_error("write failed: " + dir + "/grid.json");
  std::printf("%s: %lld cells (box %d x %d x %d) in %zu block(s), %s, cell size %.6g to %.6g m\n", dir.c_str(),
              (long long)total, n[0], n[1], n[2], g.blocks.size(), uniform ? "uniform" : "stretched", low, high);
}

int main(int argc, char** argv) {
  try {
    const Options o = read_options(argc, argv);
    if (o.geometry.empty() || o.geometry.find_first_of("/\\\" ") != std::string::npos)
      throw std::runtime_error("bad geometry name");
    const std::vector<std::string> levels{"coarse", "medium", "fine"};
    int factor = 1;
    bool any = false;
    for (const std::string& l : levels) {
      if (o.level == l || o.level == "all") make(o, l, factor), any = true;
      factor *= o.ratio;
    }
    if (!any) throw std::runtime_error("unknown level " + o.level);
  } catch (const std::exception& e) {
    if (*e.what())
      std::cerr << "box: " << e.what() << "\nRun box without arguments for help.\n";
    else
      std::cerr << kUsage;
    return 2;
  }
}
