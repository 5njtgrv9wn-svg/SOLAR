#pragma once
#include "output.h"
#include <cstdint>
#include <sstream>

namespace solar {
struct Recovery {
  bool save=false;
  fs::path from;
  int pause=-1;
  bool paused(int count,double t,double end) const { return count==pause+1 && t<end; }
};

// Every log is append-only. Hash only its new bytes at a checkpoint.
// The last signature is shared by the ordered snapshot pairs.
struct OutputChecks {
  static constexpr std::uint64_t seed=14695981039346656037ull;
  std::array<std::uint64_t,4> sums{seed,seed,seed,seed};
  std::array<std::uint64_t,3> positions{};
  int frames=0;
};

// A restart is a continuation of the same run. Store arrays at the
// precision of the downloaded state, including staggered velocities.
// The compact float32 plot files are never used to reconstruct a state.
class Checkpoint {
  fs::path source,destination;
  bool loading;
  std::fstream f;
  std::uint64_t digest=OutputChecks::seed;
  void mix(const void*,size_t);
  void transfer(void*,size_t);
  template<class T> void value(T& x) {
    static_assert(std::is_same_v<T,int> || std::is_same_v<T,double> || std::is_same_v<T,std::uint64_t>);
    transfer(&x,sizeof x);
  }
  void value(Field& x) { transfer(x.data(),x.size()*sizeof(double)); }
  template<size_t n> void value(std::array<double,n>& x) { transfer(x.data(),n*sizeof(double)); }
  struct Log { const char* name; std::ofstream* stream; std::uint64_t bytes; };
  std::vector<Log> logs;
  void update(OutputChecks&,int count) const;
  void copy_outputs(const Case&,int count,int step,double time,int variables);
public:
  Checkpoint(const Case&,const fs::path& out,const fs::path& from,const std::string& settings);
  template<class... T> void state(T&... fields) { (value(fields),...); }
  void log(const char*,std::ofstream&);
  void finish(const Case&,int count,int step,double time,int variables,OutputChecks&);
};
} // namespace solar
