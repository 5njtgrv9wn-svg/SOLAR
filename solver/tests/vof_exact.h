#pragma once
#include <algorithm>
#include <cmath>

namespace vof_reference {
inline double sq(double x) { return x*x; }
// Independent circle-square intersection. Coordinates are in cell widths.
// Integrate both area and the first radial moment when axisymmetric.
inline double disk(double x, double z, double r, bool axis=false) {
  if (sq(std::max(0.,std::abs(x)-.5))+sq(std::max(0.,std::abs(z)-.5))>=r*r) return 0;
  if (sq(std::abs(x)+.5)+sq(std::abs(z)+.5)<=r*r) return 1;
  auto above = [&](double t) {
    t=std::max(t,0.);
    if (t>=r) return 0.;
    double span=std::sqrt(r*r-t*t), a=std::max(-span,x-.5), b=std::min(span,x+.5);
    if (a>=b) return 0.;
    auto prim=[&](double u) {
      double s=std::sqrt(std::max(0.,r*r-u*u));
      return axis ? -(s*s*s/3+t*u*u/2)/x : .5*(u*s+r*r*std::atan2(u,s))-t*u;
    };
    return prim(b)-prim(a);
  };
  return std::clamp((above(z-.5)-above(z+.5))+(above(-z-.5)-above(-z+.5)),0.,1.);
}
template<class F> double integrate(const F& f, double a, double b, double fa, double fm, double fb, int depth) {
  double m=(a+b)/2, l=f((a+m)/2), r=f((b+m)/2);
  double coarse=(fa+4*fm+fb)/6, fine=(fa+4*l+2*fm+4*r+fb)/12;
  if (depth==0 || std::abs(coarse-fine)<1e-9) return (b-a)*(fine+(fine-coarse)/15);
  return integrate(f,a,m,fa,l,fm,depth-1)+integrate(f,m,b,fm,r,fb,depth-1);
}
inline double sphere(double x, double y, double z, double r) {
  if (sq(std::max(0.,std::abs(x)-.5))+sq(std::max(0.,std::abs(y)-.5))+sq(std::max(0.,std::abs(z)-.5))>=r*r) return 0;
  if (sq(std::abs(x)+.5)+sq(std::abs(y)+.5)+sq(std::abs(z)+.5)<=r*r) return 1;
  auto slice=[&](double t){return disk(x,z,std::sqrt(std::max(0.,r*r-t*t)));};
  return std::clamp(integrate(slice,y-.5,y+.5,slice(y-.5),slice(y),slice(y+.5),15),0.,1.);
}

} // namespace vof_reference
