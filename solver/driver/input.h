#pragma once
#include "contract.h"
#include "../../fluids/json.h"
#include <algorithm>
#include <array>
#include <filesystem>
#include <numbers>
#include <set>
#include <string_view>

namespace solar {
namespace fs = std::filesystem;
using Index = std::array<int,3>;
constexpr double pi = std::numbers::pi;
constexpr int wall = 1, slip = 2, atmosphere = 3, outlet = 4, inlet = 5, copy_flag = 6;

inline void require(bool ok, const std::string& message) {
  if (!ok) throw std::runtime_error(message);
}
inline bool close(double a, double b) {
  return std::abs(a-b) <= 1.e-11*std::max({1.e-15,std::abs(a),std::abs(b)});
}
inline void keys(const Json& o, std::initializer_list<std::string_view> allowed, const std::string& where) {
  require(o.type==Json::Object, where+" must be an object");
  for (const auto& [k,v] : o.obj)
    require(std::find(allowed.begin(),allowed.end(),k)!=allowed.end(), where+": unknown key "+k);
}
inline double number(const Json& j, const std::string& key, double fallback) {
  return j.has(key) ? j.number(key) : fallback;
}
inline bool boolean(const Json& j, const std::string& key, bool fallback=false) {
  if (!j.has(key)) return fallback;
  require(j.at(key).type==Json::Bool,key+" must be true or false");
  return j.at(key).b;
}
inline Vec3 vector3(const Json& q, const std::string& name) {
  require(q.type==Json::Array && q.arr.size()==3, name+" needs [x,y,z]");
  Vec3 v;
  for (int d=0;d<3;++d) {
    require(q.arr[d].type==Json::Number, name+" must contain only numbers");
    v[d]=q.arr[d].num;
  }
  return v;
}
inline double length2(const Vec3& a) {
  return a[0]*a[0]+a[1]*a[1]+a[2]*a[2];
}
inline Vec3 offset(const Vec3& a,const Vec3& b) {return {a[0]-b[0],a[1]-b[1],a[2]-b[2]};}
inline double dot(const Vec3& a,const Vec3& b) {return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
inline Index strides(const Setup& s) {return {1,s.n(0)+6,(s.n(0)+6)*(s.n(1)+6)};}
inline double width(const Setup& s,int d,int i) {return s.lines[d][i+1]-s.lines[d][i];}
inline double centre(const Setup& s,int d,int i) {return 0.5*(s.lines[d][i+1]+s.lines[d][i]);}
inline double volume(const Setup& s,int i,int j,int k) {
  return width(s,0,i)*width(s,2,k)*(s.axisymmetric ? 2*pi*centre(s,0,i) : width(s,1,j));
}
template<class F> void cells(const Setup& s,F f) {
  for (int k=0;k<s.n(2);++k) for (int j=0;j<s.n(1);++j) for (int i=0;i<s.n(0);++i) {
    auto c=s.index(i,j,k);
    if (s.flags[c]==0) f(i,j,k,c);
  }
}
struct Shape {
  enum Form {Sphere, Box, Halfspace, Cylinder, Wave} type;
  Vec3 a{},b{};
  double radius=0, z0=0, amplitude=0, wavelength=0;
  bool first=false;
};
struct Probe { Vec3 xyz{}; Index ijk{}; };
struct Case {
  Setup setup;
  std::string name, geometry, level, kind;
  std::array<std::string,2> fluids;
  double temperature=0,p_abs=101325, hmin=0,hmax=0;
  double t_end=0, interval=0, dt_cap=0, cfl=.35, sigma_factor=.5;
  int max_steps=1000000,history_every=1,blocks=0;
  size_t count=0;
  Vec3 velocity{};
  double pressure=0, period=0;
  bool transport=false,background=false,closed=true;
  std::vector<Shape> shapes;
  std::vector<Probe> probes;
  std::vector<std::string> warnings;
  std::array<double,2> table_error{},shear_limit{};
  std::array<std::string,2> mu_model{};
  std::string source;
  int fluid(const std::string& id) const {
    require(id==fluids[0] || id==fluids[1], "unknown fluid in this case: "+id);
    return id==fluids[0] ? 0 : 1;
  }
};
void identifier(const std::string&);
int pos_int(double);
Shape shape(const Case&,const Json&);
void output_spec(Case&,const Json& root,const Json& output);
Field fraction_field(const Case&);
Case read_case(const fs::path& input,const fs::path& grid,const fs::path& database);
void read_grid(Case&,const fs::path& grid,const Json& bc);
State initial_state(const Case&);
void vortex_velocity(const Case&,double time,VectorField&);
double safe_rate(const Setup&, const VectorField&);
} // namespace solar
