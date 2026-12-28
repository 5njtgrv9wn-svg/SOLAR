// Thin layer over Metal: buffers shared with the CPU, kernels by name, batched command buffers.
#pragma once
#include <cstddef>
#include <memory>
#include <string>

class Gpu {
 public:
  struct Impl;
  explicit Gpu(const char* source);
  ~Gpu();
  struct Buffer { void* id = nullptr; void* data = nullptr; size_t bytes = 0; template <class T> T* as() const { return static_cast<T*>(data); } };
  Buffer make(size_t bytes);                 // zeroed; lives as long as the Gpu
  // Encodes one kernel over w*h*d threads. Buffers go to slots 1, 2, ...; the constants to slot 0.
  // Every call sees the results of the calls before it.
  void run(const char* kernel, const void* constants, size_t bytes, const Buffer* buffers, size_t count, int w, int h = 1, int d = 1);
  void commit();                             // start the encoded work
  void wait();                               // commit and wait until all work has finished; throws on a GPU error
  double seconds() const;                    // GPU time so far
 private:
  std::unique_ptr<Impl> p;
};
