// A device runs kernels by name: Metal, or the CPU threads as the reference. Both compile the same kernel source.
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <tuple>
#include <type_traits>
#include <vector>
#include "metal.h"
#include "parallel.h"

struct Pos { unsigned x, y, z; };
template <class T> struct ArgsOf { int n[3] = {1, 1, 1}; int i[9] = {}; T r[20] = {}; };
struct Buffer { Gpu::Buffer b; template <class T> T* as() const { return b.as<T>(); } };

template <class T> struct Device {
  virtual ~Device() = default;
  virtual Buffer make(size_t bytes) = 0;                                      // zeroed
  // Work is done in the order of the calls. Host access to buffers only after wait().
  virtual void run(const char* kernel, const ArgsOf<T>& a, std::initializer_list<Buffer> b, int w, int h = 1, int d = 1) = 0;
  virtual void commit() {}
  virtual void wait() {}
  virtual double seconds() const { return 0; }
  virtual const char* name() const = 0;
  Buffer reals(size_t n) { return make(n * sizeof(T)); }
  Buffer ints(size_t n) { return make(n * 4); }
};

template <class T> using CpuKernel = std::function<void(const ArgsOf<T>&, void* const*, int, int, int)>;
template <class T> using CpuTable = std::map<std::string, CpuKernel<T>>;

// Keep the function a compile-time constant inside the x loop. The function
// pointer was previously indirect at *each* cell, preventing vectorization.
template<class T, auto Fn, class Signature=decltype(Fn)> struct CpuWrap;
template<class T, auto Fn, class... X>
struct CpuWrap<T,Fn,void (*)(const ArgsOf<T>&, X...)> {
  template<int grain, bool rows, size_t... I> static CpuKernel<T> bind(std::index_sequence<I...>) {
    using Tup = std::tuple<X...>;
    return [](const ArgsOf<T>& a, void* const* b, int w, int h, int d) {
      // One invocation of a row reduction visits nx cells. Split only
      // between rows so the compensated sum keeps the same order.
      const int items = rows ? grain / std::max(1,a.n[0]) : grain;
      parallel_range(size_t(h)*size_t(d), [&](size_t lo, size_t hi) {
        for (size_t q=lo;q<hi;++q) {
          unsigned j=unsigned(q%size_t(h)), k=unsigned(q/size_t(h));
          for (int i=0;i<w;++i)
            Fn(a,static_cast<std::tuple_element_t<I,Tup>>(b[I])...,Pos{unsigned(i),j,k});
        }
      },size_t(std::max(1,items/std::max(1,w))));
    };
  }
  template<int grain = 16384, bool rows = false> static CpuKernel<T> make() {
    return bind<grain,rows>(std::make_index_sequence<sizeof...(X)-1>{});
  }
};
#define REG(name, ...) t[#name] = CpuWrap<real,&name>::make<__VA_ARGS__>();

template <class T> class CpuDevice : public Device<T> {
  CpuTable<T> table; std::vector<std::unique_ptr<char[]>> mem;
 public:
  explicit CpuDevice(CpuTable<T> t) : table(std::move(t)) {}
  Buffer make(size_t bytes) override {
    bytes = std::max<size_t>(bytes, 16);
    mem.emplace_back(new char[bytes]()); Buffer r; r.b.data = mem.back().get(); r.b.bytes = bytes; return r;
  }
  void run(const char* k, const ArgsOf<T>& a, std::initializer_list<Buffer> b, int w, int h, int d) override {
    auto it = table.find(k);
    if (it == table.end()) throw std::runtime_error(std::string("no kernel ") + k);
    void* p[31]; size_t n = 0;
    for (auto& x : b) p[n++] = x.b.data;
    if (w > 0 && h > 0 && d > 0) it->second(a, p, w, h, d);
  }
  const char* name() const override { return sizeof(T) == 4 ? "cpu, single" : "cpu, double"; }
};

class GpuDevice : public Device<float> {
  Gpu g;
 public:
  explicit GpuDevice(const char* source) : g(source) {}
  Buffer make(size_t bytes) override { return {g.make(bytes)}; }
  void run(const char* k, const ArgsOf<float>& a, std::initializer_list<Buffer> b, int w, int h, int d) override {
    Gpu::Buffer p[30]; size_t n = 0;
    for (auto& x : b) p[n++] = x.b;
    g.run(k, &a, sizeof a, p, n, w, h, d);
  }
  void commit() override { g.commit(); }
  void wait() override { g.wait(); }
  double seconds() const override { return g.seconds(); }
  const char* name() const override { return "gpu"; }
};
