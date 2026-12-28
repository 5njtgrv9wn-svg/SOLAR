#pragma once
#include "input.h"
#include <chrono>
#include <functional>
#include <fstream>
#include <string>

namespace solar {
std::string quote(std::string_view);
std::ofstream stream(const fs::path&);
void prepare_directory(const Case&,const fs::path&);
using Values=std::function<double(int,size_t)>;
void snapshot(const Case&,const fs::path&,int frame,int step,double time,const Values&,bool compressible=false);
struct Measures {
  double v1=0,v2=0,energy=0,speed=0,z=0,rise=0;
  double circularity=0,front=0,p1=0,p2=0;
  double lo=1,hi=0;
};
Measures measure(const Case&,const State&);
struct Run {
  using Clock=std::chrono::steady_clock;
  const Case& c;
  fs::path out;
  std::ofstream history,probes;
  Clock::time_point start=Clock::now();
  double elapsed=0;
  int step=0,frame=0,pressure_misses=0,viscous_misses=0;
  int pressure_refinements=0;
  double peak_first_pressure=0;
  double time=0,dt=0,initial=0,flux=0,balance=0,max_balance=0;
  double peak_div=0,peak_pr=0,peak_vr=0,peak_shear=0,min_c=1,max_c=0;
  Stats stats;
  Measures values;
  Run(const Case&,const fs::path&);
  double seconds() const;
  void observe(const State&);
  void record(const Stats&);
  void write_frame(const State&);
  void status(const std::string&,const std::string& detail="") const;
};
void describe(std::ostream&,const Case&);
} // namespace solar
