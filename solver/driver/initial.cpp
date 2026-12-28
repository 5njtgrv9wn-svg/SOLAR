// Integrate the prescribed regions in each finite volume. A uniform cell
// is classified without quadrature. In a cut cell the last covering shape
// sets the background for all later cuts, including holes and overlaps.
#include "input.h"
#include "../base/parallel.h"
#include <cmath>
#include <limits>

namespace solar {
namespace {
struct Cell {
  Vec3 lo,hi;
  bool flat,axis;
  double span(int d) const { return hi[d]-lo[d]; }
  double mid(int d) const { return (hi[d]+lo[d])/2; }
  double radial(double x) const { return axis ? x/mid(0) : 1; }
};
double sq(double x) { return x*x; }
double unit(double x) { return std::clamp(x,0.,1.); }
double norm(const Vec3& v) { return std::sqrt(length2(v)); }
Vec3 cross(const Vec3& a,const Vec3& b) {
  return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
Vec3 normalized(Vec3 v) {
  double n=norm(v);
  for (double& x:v) x/=n;
  return v;
}

enum Region { Outside, Inside, Cut };
Region classify(const Shape& h,const Cell& c) {
  double low=0,high=0;
  if (h.type==Shape::Wave) {
    low=h.z0-std::abs(h.amplitude);
    high=h.z0+std::abs(h.amplitude);
    if (c.lo[2]>=high) return Outside;
    if (c.hi[2]<=low) return Inside;
    return Cut;
  }
  if (h.type==Shape::Cylinder) {
    Vec3 d=offset(h.b,h.a), u=normalized(d);
    // Axial projection and a bounding ball around the cell first.
    Vec3 v={c.mid(0)-h.a[0],c.mid(1)-h.a[1],c.mid(2)-h.a[2]};
    double t=dot(v,u), radius=norm(offset(c.hi,c.lo))/2, r=norm(cross(v,u));
    double dt=0;
    for (int j=0;j<3;++j) dt+=.5*c.span(j)*std::abs(u[j]);
    if (t+dt<=0 || t-dt>=norm(d) || r-radius>=h.radius) return Outside;
    if (t-dt>=0 && t+dt<=norm(d) && r+radius<=h.radius) return Inside;
    return Cut;
  }
  bool boxed=true;
  for (int j=0;j<3;++j) {
    if (c.flat && j==1) continue;
    double a=c.lo[j]-h.a[j], b=c.hi[j]-h.a[j];
    if (h.type==Shape::Sphere) {
      low+=sq(std::max({0.,a,-b}));
      high+=std::max(a*a,b*b);
    } else if (h.type==Shape::Halfspace) {
      low+=std::min(a*h.b[j],b*h.b[j]);
      high+=std::max(a*h.b[j],b*h.b[j]);
    } else {
      if (c.hi[j]<=h.a[j] || c.lo[j]>=h.b[j]) return Outside;
      boxed &= c.lo[j]>=h.a[j] && c.hi[j]<=h.b[j];
    }
  }
  if (h.type==Shape::Box) return boxed?Inside:Cut;
  double limit=h.type==Shape::Sphere?sq(h.radius):0;
  return low>=limit ? Outside : high<=limit ? Inside : Cut;
}

// Partition at known edge crossings before estimating the remaining
// one-dimensional integral. This prevents missing caps smaller than a node
// spacing and makes the quadrature exact for piecewise quadratic sections.
struct Breaks {
  double lo,hi;
  std::vector<double> x;
  Breaks(double a,double b):lo(a),hi(b),x{a,b} {}
  void add(double p) { if (p>lo && p<hi) x.push_back(p); }
  void sort() {
    std::sort(x.begin(),x.end());
    x.erase(std::unique(x.begin(),x.end()),x.end());
  }
};
template<class F> double gauss(const F& f,double a,double b,double tol,int depth=0) {
  double m=(a+b)/2, r=(b-a)/2;
  auto pair=[&](double t){ return f(m+r*t)+f(m-r*t); };
  double centre=f(m);
  double coarse=(8*centre+5*pair(.7745966692414834))/9;
  double fine=(128./225)*centre+.4786286704993665*pair(.5384693101056831)
             +.2369268850561891*pair(.9061798459386640);
  if (depth>=15 || std::abs(coarse-fine)*r<=tol) return r*fine;
  return gauss(f,a,m,tol*.5,depth+1)+gauss(f,m,b,tol*.5,depth+1);
}
template<class F> double integral(Breaks& knots,const F& f,double tol) {
  knots.sort();
  double sum=0;
  for (size_t j=1;j<knots.x.size();++j)
    sum+=gauss(f,knots.x[j-1],knots.x[j],tol/(knots.x.size()-1));
  return sum;
}

// Fraction in a rectangle cut by a disk. Integrate the two halves above
// and below the centreline. The first x moment is exact for r dr dz.
double disk(double xa,double xb,double za,double zb,double cx,double cz,double r,bool axis) {
  if (!(r>0)) return 0;
  double x0=xa-cx,x1=xb-cx,z0=za-cz,z1=zb-cz;
  if (sq(std::max({0.,x0,-x1}))+sq(std::max({0.,z0,-z1}))>=r*r) return 0;
  if (std::max(x0*x0,x1*x1)+std::max(z0*z0,z1*z1)<=r*r) return 1;
  auto above=[&](double z) {
    z=std::max(z,0.);
    if (z>=r) return 0.;
    double extent=std::sqrt((r-z)*(r+z));
    double a=std::max(x0,-extent),b=std::min(x1,extent);
    if (b<=a) return 0.;
    double ha=std::sqrt(std::max(0.,(r-a)*(r+a)));
    double hb=std::sqrt(std::max(0.,(r-b)*(r+b)));
    double angle=std::atan2(std::max(0.,b*ha-a*hb),ha*hb+a*b);
    double area=(b*hb-a*ha+r*r*angle)*.5-z*(b-a);
    if (!axis) return area;
    double moment=(ha-hb)*(sq(ha)+ha*hb+sq(hb))/3-z*(b-a)*(b+a)*.5;
    return (area*cx+moment)/((xa+xb)*.5);
  };
  double area=(above(z0)-above(z1))+(above(-z1)-above(-z0));
  return unit(area/((xb-xa)*(zb-za)));
}

void sphere_knots(Breaks& ys,const Shape& h,const Cell& c) {
  for (double x:{c.lo[0],c.hi[0],h.a[0]}) for (double z:{c.lo[2],c.hi[2],h.a[2]}) {
    double v=sq(h.radius)-sq(x-h.a[0])-sq(z-h.a[2]);
    if (v>0) { ys.add(h.a[1]-std::sqrt(v)); ys.add(h.a[1]+std::sqrt(v)); }
  }
}
double sphere_fraction(const Shape& h,const Cell& c) {
  auto section=[&](double y) {
    double r=c.flat?h.radius:std::sqrt(std::max(0.,sq(h.radius)-sq(y-h.a[1])));
    return disk(c.lo[0],c.hi[0],c.lo[2],c.hi[2],h.a[0],h.a[2],r,c.axis);
  };
  if (c.flat) return section(0);
  Breaks ys(c.lo[1],c.hi[1]); sphere_knots(ys,h,c);
  return integral(ys,section,2e-11*c.span(1))/c.span(1);
}

double wave_height(const Shape& h,double x) {
  return h.z0+h.amplitude*std::cos(2*pi*(x/h.wavelength));
}
void wave_knots(Breaks& xs,const Shape& h,const Cell& c) {
  if (h.amplitude==0) return;
  auto phase_knots=[&](double p) {
    double start=std::ceil(xs.lo/h.wavelength-p)+p;
    for (double j=start;j*h.wavelength<xs.hi && j+1>j;++j) xs.add(j*h.wavelength);
  };
  // Include extrema as well as crossings. A tangent edge at the midpoint
  // would otherwise classify a whole interval as completely full or empty.
  phase_knots(0); phase_knots(.5);
  for (double z:{c.lo[2],c.hi[2]}) {
    double t=(z-h.z0)/h.amplitude;
    if (std::abs(t)>=1) continue;
    double phase=std::acos(t)/(2*pi);
    phase_knots(phase); phase_knots(-phase);
  }
}

// Integrate clipped cosine segments. Full periods have their weighted
// centroid at the period midpoint, including for an axisymmetric mesh.
double wave_fraction(const Shape& h,const Cell& c) {
  auto piece=[&](double lo,double hi,bool radial) {
    if (hi<=lo) return 0.;
    Breaks xs(lo,hi);
    wave_knots(xs,h,c); xs.sort();
    double sum=0;
    for (size_t j=1;j<xs.x.size();++j) {
      double a=xs.x[j-1],b=xs.x[j],w=b-a,m=(a+b)*.5;
      double v=wave_height(h,m)-c.lo[2],weight=radial?m/c.mid(0):1;
      if (v<=0) continue;
      if (v>=c.span(2)) { sum+=w*weight; continue; }
      double t=pi*w/h.wavelength, phase=2*pi*(m/h.wavelength);
      double sinc=t==0?1:std::sin(t)/t;
      double z=(h.z0-c.lo[2])+h.amplitude*sinc*std::cos(phase);
      sum+=weight*w*z/c.span(2);
      if (radial) {
        double corr=std::abs(t)<1e-3?t*(-1./3+t*t/30):(std::cos(t)-sinc)/t;
        sum+=h.amplitude*.5*w*w*std::sin(phase)*corr/(c.mid(0)*c.span(2));
      }
    }
    return sum;
  };
  double a=std::ceil(c.lo[0]/h.wavelength)*h.wavelength;
  double b=std::floor(c.hi[0]/h.wavelength)*h.wavelength;
  if (b<=a) return piece(c.lo[0],c.hi[0],c.axis)/c.span(0);
  double mean=piece(0,h.wavelength,false)/h.wavelength;
  return (piece(c.lo[0],a,c.axis)+piece(b,c.hi[0],c.axis)+(b-a)*c.radial(.5*(a+b))*mean)/c.span(0);
}

// Half-space section at fixed y. The z fill is linear between crossings
// with horizontal cell edges. A two-point Gauss rule integrates even r*C.
double plane_fraction(const Shape& h,const Cell& c) {
  auto section=[&](double y) {
    double b=c.flat?0:(y-h.a[1])*h.b[1];
    double bottom=(c.lo[2]-h.a[2])*h.b[2]+b;
    double dz=c.span(2)*h.b[2];
    Breaks xs(c.lo[0],c.hi[0]);
    if (h.b[0]!=0) for (double z:{bottom,bottom+dz}) xs.add(h.a[0]-z/h.b[0]);
    xs.sort();
    double sum=0;
    for (size_t j=1;j<xs.x.size();++j) {
      double left=xs.x[j-1],right=xs.x[j],mid=(left+right)/2,off=(right-left)/std::sqrt(12.);
      for (double x:{mid-off,mid+off}) {
        double p=bottom+(x-h.a[0])*h.b[0];
        double fill=dz==0?double(p<=0):dz>0?unit(-p/dz):unit(1+p/dz);
        sum+=(right-left)*.5*fill*c.radial(x);
      }
    }
    return sum/c.span(0);
  };
  if (c.flat || h.b[1]==0) return section(0);
  Breaks ys(c.lo[1],c.hi[1]);
  for (double x:{c.lo[0],c.hi[0]}) for (double z:{c.lo[2],c.hi[2]})
    ys.add(h.a[1]-((x-h.a[0])*h.b[0]+(z-h.a[2])*h.b[2])/h.b[1]);
  return integral(ys,section,1e-12*c.span(1))/c.span(1);
}

// Return the segment of a line inside a finite cylinder. Intersect the two
// cap planes and the quadratic tube separately, including directions
// exactly parallel or perpendicular to the axis.
struct Interval {
  double a,b;
  void clip(double lo,double hi) { a=std::max(a,lo); b=std::min(b,hi); }
  bool valid() const { return b>a; }
};
Interval cylinder_segment(const Shape& h,Vec3 p,int d,Interval limits) {
  Vec3 axis=offset(h.b,h.a),u=normalized(axis);
  Vec3 e{}; e[d]=1;
  Vec3 q=offset(p,h.a);
  double t=dot(q,u),L=norm(axis);
  if (u[d]==0) {
    if (t<0 || t>L) return {0,0};
  } else {
    double a=-t/u[d], b=(L-t)/u[d];
    limits.clip(std::min(a,b),std::max(a,b));
  }
  Vec3 v=cross(e,u), r=cross(q,u);
  double a=length2(v);
  if (a==0) return length2(r)<=sq(h.radius)?limits:Interval{0,0};
  double center=-dot(v,r)/a;
  double disc=sq(h.radius)-length2(cross(v,r))/a;
  if (disc<=0) return {0,0};
  double delta=std::sqrt(disc/a);
  limits.clip(center-delta,center+delta);
  return limits;
}

// Plane sections normal to an arbitrary cylinder axis are disks. Clip a
// circumscribed square by the six cell planes, then integrate each polygon
// edge as triangles inside the disk and circular sectors outside it.
struct Point { double x,y; };
double edge_area(Point a,Point b,double radius) {
  Point v{b.x-a.x,b.y-a.y};
  double len=sq(v.x)+sq(v.y);
  if (len==0) return 0;
  double center=-(a.x*v.x+a.y*v.y)/len;
  double delta2=(sq(radius)-sq(a.x*v.y-a.y*v.x)/len)/len;
  double delta=std::sqrt(std::max(0.,delta2));
  double lo=unit(center-delta),hi=unit(center+delta);
  auto at=[&](double t){ return Point{a.x+t*v.x,a.y+t*v.y}; };
  auto sector=[&](Point p,Point q){
    return sq(radius)*std::atan2(p.x*q.y-p.y*q.x,p.x*q.x+p.y*q.y);
  };
  Point l=at(lo),r=at(hi);
  return .5*(sector(a,l)+(l.x*r.y-l.y*r.x)+sector(r,b));
}

double cylinder_fraction(const Shape& h,const Cell& c) {
  Vec3 axis=offset(h.b,h.a),u=normalized(axis);
  for (int d=0;d<3;++d) if (axis[(d+1)%3]==0 && axis[(d+2)%3]==0) {
    int e=(d+1)%3,f=(d+2)%3;
    Interval cut{c.lo[d],c.hi[d]};
    cut.clip(std::min(h.a[d],h.b[d]),std::max(h.a[d],h.b[d]));
    if (!cut.valid()) return 0;
    return (cut.b-cut.a)/c.span(d)*disk(c.lo[e],c.hi[e],c.lo[f],c.hi[f],h.a[e],h.a[f],h.radius,false);
  }
  Vec3 e=normalized(cross(u,std::abs(u[0])<.8?Vec3{1,0,0}:Vec3{0,1,0})),f=cross(u,e);
  double R=h.radius;
  Vec3 mid{c.mid(0),c.mid(1),c.mid(2)};
  double tm=dot(offset(mid,h.a),u),dt=0;
  for (int j=0;j<3;++j) dt+=c.span(j)*std::abs(u[j])*.5;
  Breaks ts(std::max(0.,tm-dt),std::min(norm(axis),tm+dt));
  if (ts.hi<=ts.lo) return 0;
  for (int d=0;d<3;++d) {
    int a=(d+1)%3,b=(d+2)%3;
    for (double pa:{c.lo[a],c.hi[a]}) for (double pb:{c.lo[b],c.hi[b]}) {
      Vec3 p{}; p[a]=pa; p[b]=pb;
      Interval edge=cylinder_segment(h,p,d,{c.lo[d],c.hi[d]});
      for (double pd:{c.lo[d],c.hi[d],edge.a,edge.b}) {
        p[d]=pd; ts.add(dot(offset(p,h.a),u));
      }
    }
    if (u[d]!=0) for (double pd:{c.lo[d],c.hi[d]}) {
      double reach=R*std::hypot(e[d],f[d]);
      ts.add((pd-h.a[d]-reach)/u[d]); ts.add((pd-h.a[d]+reach)/u[d]);
    }
  }
  auto area=[&](double t) {
    // Clipping a convex quadrilateral against six planes gives <=10 edges.
    std::array<Point,12> cur{{{-R,-R},{R,-R},{R,R},{-R,R}}},next{};
    int count=4;
    for (int d=0;d<3;++d) for (double sign:{-1.,1.}) {
      double bound=(sign<0?c.lo[d]:c.hi[d])-h.a[d]-t*u[d];
      auto distance=[&](Point p){ return sign*(e[d]*p.x+f[d]*p.y-bound); };
      int used=0;
      for (int i=0;i<count;++i) {
        Point p=cur[i],q=cur[(i+1)%count];
        double a=distance(p),b=distance(q);
        if (a<=0) next[used++]=p;
        if ((a<0 && b>0) || (a>0 && b<0)) {
          double s=a/(a-b);
          next[used++]={p.x+s*(q.x-p.x),p.y+s*(q.y-p.y)};
        }
      }
      if (used<3) return 0.;
      count=used; cur.swap(next);
    }
    double result=0;
    for (int i=0;i<count;++i) result+=edge_area(cur[i],cur[(i+1)%count],R);
    return std::max(0.,result);
  };
  double V=c.span(0)*c.span(1)*c.span(2);
  return integral(ts,area,5e-10*V)/V;
}

double single_fraction(const Shape& h,const Cell& c) {
  if (h.type==Shape::Sphere) return sphere_fraction(h,c);
  if (h.type==Shape::Cylinder) return cylinder_fraction(h,c);
  if (h.type==Shape::Halfspace) return plane_fraction(h,c);
  if (h.type==Shape::Wave) return wave_fraction(h,c);
  double fraction=1;
  for (int d=0;d<3;++d) if (d!=1 || !c.flat) {
    double lo=std::max(h.a[d],c.lo[d]),hi=std::min(h.b[d],c.hi[d]);
    fraction*=(hi-lo)/c.span(d);
    if (d==0) fraction*=c.radial(.5*(lo+hi));
  }
  return fraction;
}

// Multiple shapes cutting the same cell. At fixed (x,y) compute intervals
// in z and paint them in input order. A product of cell-average fractions
// would lose the geometry when a shape crosses or covers a previous cut.
Interval segment(const Shape& h,const Cell& c,double x,double y) {
  Interval z{c.lo[2],c.hi[2]};
  if (h.type==Shape::Sphere) {
    double r2=sq(h.radius)-sq(x-h.a[0])-(c.flat?0:sq(y-h.a[1]));
    if (r2<=0) return {0,0};
    double r=std::sqrt(r2);
    z.clip(h.a[2]-r,h.a[2]+r);
  } else if (h.type==Shape::Box) {
    if (x<h.a[0] || x>h.b[0] || (!c.flat && (y<h.a[1] || y>h.b[1]))) return {0,0};
    z.clip(h.a[2],h.b[2]);
  } else if (h.type==Shape::Halfspace) {
    double v=(x-h.a[0])*h.b[0]+(c.flat?0:(y-h.a[1])*h.b[1]);
    if (h.b[2]>0) z.b=std::min(z.b,h.a[2]-v/h.b[2]);
    else if (h.b[2]<0) z.a=std::max(z.a,h.a[2]-v/h.b[2]);
    else if (v>0) return {0,0};
  } else if (h.type==Shape::Wave) z.b=std::min(z.b,wave_height(h,x));
  else return cylinder_segment(h,{x,y,0},2,z);
  return z;
}

using Cuts=std::vector<const Shape*>;
// The order of the z endpoints can change *inside* a cell, far from
// any edge crossing. Partition there too. In 3D the section topology
// changes at vertices of the arrangement of planes. Use coordinates
// relative to the lower corner for small cells far from the origin.
struct Plane { Vec3 n; double r; };  // n . (p - lo) = r
using Planes=std::vector<Plane>;
Planes overlap_planes(const Cuts& cuts,const Cell& c) {
  Planes planes;
  for (auto h:cuts) if (h->type==Shape::Halfspace) {
    Vec3 n=h->b;
    if (c.flat) n[1]=0;
    planes.push_back({n,dot(n,offset(h->a,c.lo))});
  }
  // Rectangular cuts alone already have all their breakpoints.
  if (planes.empty()) return planes;
  for (int d:{0,1,2}) {
    if (c.flat && d==1) continue;
    Vec3 n{}; n[d]=1;
    if (d!=1) {
      planes.push_back({n,0});
      planes.push_back({n,c.span(d)});
    }
    for (auto h:cuts) if (h->type==Shape::Box)
      for (double t:{h->a[d],h->b[d]})
        if (t>c.lo[d] && t<c.hi[d]) planes.push_back({n,t-c.lo[d]});
  }
  return planes;
}
void planar_x_knots(Breaks& xs,const Planes& planes,const Cell& c,double y) {
  for (size_t i=0;i<planes.size();++i) for (size_t j=0;j<i;++j) {
    auto& a=planes[i]; auto& b=planes[j];
    double det=a.n[0]*b.n[2]-a.n[2]*b.n[0];
    if (det==0) continue;
    double ra=a.r-a.n[1]*(y-c.lo[1]),rb=b.r-b.n[1]*(y-c.lo[1]);
    double z=(a.n[0]*rb-b.n[0]*ra)/det;
    if (z>=0 && z<=c.span(2)) xs.add(c.lo[0]+(ra*b.n[2]-rb*a.n[2])/det);
  }
}
void planar_y_knots(Breaks& ys,const Planes& planes,const Cell& c) {
  for (size_t i=0;i<planes.size();++i) for (size_t j=0;j<i;++j) {
    auto& a=planes[i]; auto& b=planes[j];
    Vec3 ab=cross(a.n,b.n);
    for (size_t k=0;k<j;++k) {
      auto& d=planes[k];
      double det=dot(ab,d.n);
      if (det==0) continue;
      double y=(a.r*cross(b.n,d.n)[1]+b.r*cross(d.n,a.n)[1]+d.r*ab[1])/det;
      ys.add(c.lo[1]+y);
    }
  }
}
void section_knots(Breaks& xs,const Cuts& cuts,const Cell& c,double y) {
  for (auto p:cuts) {
    const Shape& h=*p;
    if (h.type==Shape::Sphere) {
      double r2=sq(h.radius)-(c.flat?0:sq(y-h.a[1]));
      for (double z:{c.lo[2],c.hi[2],h.a[2]}) {
        double u=r2-sq(z-h.a[2]);
        if (u>0) { xs.add(h.a[0]-std::sqrt(u)); xs.add(h.a[0]+std::sqrt(u)); }
      }
    } else if (h.type==Shape::Wave) wave_knots(xs,h,c);
    else if (h.type==Shape::Box) { xs.add(h.a[0]); xs.add(h.b[0]); }
    else if (h.type==Shape::Halfspace && h.b[0]!=0) {
      for (double z:{c.lo[2],c.hi[2]})
        xs.add(h.a[0]-((z-h.a[2])*h.b[2]+(c.flat?0:(y-h.a[1])*h.b[1]))/h.b[0]);
    } else if (h.type==Shape::Cylinder) {
      for (double z:{c.lo[2],c.hi[2],h.a[2],h.b[2]}) {
        Interval v=cylinder_segment(h,{0,y,z},0,{xs.lo,xs.hi});
        if (v.valid()) { xs.add(v.a); xs.add(v.b); }
      }
      Vec3 u=normalized(offset(h.b,h.a));
      for (auto a:{h.a,h.b}) {
        double reach=h.radius*std::hypot(u[1],u[2]);
        xs.add(a[0]-reach); xs.add(a[0]+reach);
      }
    }
  }
}

double painted_fraction(const Cuts& cuts,const Cell& c,bool background) {
  auto planes=overlap_planes(cuts,c);
  std::vector<Interval> column(cuts.size());
  std::vector<double> points;
  points.reserve(2*cuts.size()+2);
  auto section=[&](double y) {
    Breaks xs(c.lo[0],c.hi[0]); section_knots(xs,cuts,c,y);
    planar_x_knots(xs,planes,c,y);
    auto length=[&](double x) {
      points.clear(); points.push_back(c.lo[2]); points.push_back(c.hi[2]);
      for (size_t i=0;i<cuts.size();++i) {
        auto z=segment(*cuts[i],c,x,y); column[i]=z;
        if (z.valid()) { points.push_back(z.a); points.push_back(z.b); }
      }
      std::sort(points.begin(),points.end());
      double total=0;
      for (size_t j=1;j<points.size();++j) {
        if (points[j]==points[j-1]) continue;
        double m=(points[j]+points[j-1])*.5;
        bool first=background;
        for (size_t i=0;i<cuts.size();++i) if (column[i].valid() && column[i].a<=m && column[i].b>=m) {
          first=cuts[i]->first; break;  // cuts are stored last to first
        }
        if (first) total+=points[j]-points[j-1];
      }
      return total*c.radial(x)/c.span(2);
    };
    return integral(xs,length,2e-10*c.span(0))/c.span(0);
  };
  if (c.flat) return section(0);
  Breaks ys(c.lo[1],c.hi[1]);
  planar_y_knots(ys,planes,c);
  for (auto p:cuts) {
    const Shape& h=*p;
    if (h.type==Shape::Sphere) sphere_knots(ys,h,c);
    else if (h.type==Shape::Box) { ys.add(h.a[1]); ys.add(h.b[1]); }
    else if (h.type==Shape::Halfspace && h.b[1]!=0) {
      for (double x:{c.lo[0],c.hi[0]}) for (double z:{c.lo[2],c.hi[2]})
        ys.add(h.a[1]-((x-h.a[0])*h.b[0]+(z-h.a[2])*h.b[2])/h.b[1]);
    } else if (h.type==Shape::Cylinder) {
      Vec3 u=normalized(offset(h.b,h.a));
      for (auto a:{h.a,h.b}) {
        double reach=h.radius*std::hypot(u[0],u[2]);
        ys.add(a[1]-reach); ys.add(a[1]+reach);
      }
    }
  }
  return integral(ys,section,2e-9*c.span(1))/c.span(1);
}

double fraction(const Case& cfg,const Cell& cell,Cuts& cuts) {
  cuts.clear();
  bool background=cfg.background;
  for (auto it=cfg.shapes.rbegin();it!=cfg.shapes.rend();++it) {
    Region region=classify(*it,cell);
    if (region==Inside) { background=it->first; break; }
    if (region==Cut) cuts.push_back(&*it);
  }
  while (!cuts.empty() && cuts.back()->first==background) cuts.pop_back();
  if (cuts.empty()) return double(background);
  double v;
  if (cuts.size()==1) {
    double fill=single_fraction(*cuts[0],cell);
    v=background?1-fill:fill;
  } else v=painted_fraction(cuts,cell,background);
  return unit(v);
}

// Set both low and high physical faces, including high-side patch data.
// This makes the rate estimate agree with the first transported velocity.
template<class Velocity> void fill_velocity(const Setup& s,VectorField& U,const Velocity& value) {
  auto stride=strides(s);
  for (int d=0;d<3;++d) {
    auto& u=U[d];
    u.assign(s.size(),0);
    if (s.n(1)==1 && d==1) continue;
    for (int k=0;k<s.n(2)+(d==2);++k) for (int j=0;j<s.n(1)+(d==1);++j) for (int i=0;i<s.n(0)+(d==0);++i) {
      auto c=s.index(i,j,k);
      int a=s.flags[c-stride[d]],b=s.flags[c];
      auto fluid=[](int f){ return f==0 || (f&15)==copy_flag; };
      if (!fluid(a) && !fluid(b)) continue;
      int f=fluid(a)?b:a,type=f&15;
      if (type==inlet) u[c]=s.patches[8*(f>>4)+d];
      else if (type!=wall && type!=slip) u[c]=value(d,i,j,k);
    }
  }
}
} // namespace

Field fraction_field(const Case& cfg) {
  const auto& s=cfg.setup;
  Field f(s.size());
  parallel_range(size_t(s.n(2))*s.n(1),[&](size_t first,size_t last){
    Cuts cuts;
    for (size_t row=first;row<last;++row) {
      int j=int(row%s.n(1)),k=int(row/s.n(1));
      for (int i=0;i<s.n(0);++i) {
        auto c=s.index(i,j,k);
        if (s.flags[c]!=0) continue;
        Cell cell{{s.lines[0][i],s.lines[1][j],s.lines[2][k]},
                  {s.lines[0][i+1],s.lines[1][j+1],s.lines[2][k+1]},s.n(1)==1,s.axisymmetric};
        f[c]=fraction(cfg,cell,cuts);
      }
    }
  },4);
  for (double c:f) if (!std::isfinite(c)) throw std::runtime_error("non-finite initial shape integral");
  return f;
}

State initial_state(const Case& cfg) {
  const auto& s=cfg.setup;
  State q;
  q.c=fraction_field(cfg);
  q.p.assign(s.size(),cfg.pressure);
  if (cfg.period>0) vortex_velocity(cfg,0,q.u);
  else fill_velocity(s,q.u,[&](int d,int,int,int){ return cfg.velocity[d]; });
  return q;
}

void vortex_velocity(const Case& cfg,double time,VectorField& u) {
  const auto& s=cfg.setup;
  require(cfg.period>0 && !s.axisymmetric,"a vortex needs a positive period and Cartesian grid");
  // Evaluate the streamfunction at vertices. Differences form a discrete
  // curl even with nonuniform x and z spacing. Endpoints vanish exactly.
  auto weights=[&](int d){
    Field v(s.n(d)+1);
    for (int j=1;j<s.n(d);++j) v[j]=sq(std::sin(pi*s.lines[d][j]));
    return v;
  };
  Field x=weights(0),z=weights(2);
  if (s.n(1)>1) {
    // Face averages of the reversible three-dimensional deformation.
    // D sin²(pi x)/pi is the cell average of sin(2 pi x). All three
    // directional divergences share the product Dx Dy Dz, with 2-1-1=0.
    auto diff=[&](int d,const Field& f) {
      Field v(s.n(d));
      for (int i=0;i<s.n(d);++i) v[i]=(f[i+1]-f[i])/(pi*width(s,d,i));
      return v;
    };
    Field y=weights(1),dx=diff(0,x),dy=diff(1,y),dz=diff(2,z);
    double t=std::cos(pi*time/cfg.period);
    fill_velocity(s,u,[&](int d,int i,int j,int k) {
      if (d==0) return 2*t*x[i]*dy[j]*dz[k];
      if (d==1) return -t*dx[i]*y[j]*dz[k];
      return -t*dx[i]*dy[j]*z[k];
    });
    return;
  }
  double factor=std::cos(pi*time/cfg.period)/pi;
  fill_velocity(s,u,[&](int d,int i,int,int k){
    if (d==0) return factor*x[i]*(z[k+1]-z[k])/width(s,2,k);
    return -factor*z[k]*(x[i+1]-x[i])/width(s,0,i);
  });
}

double safe_rate(const Setup& s,const VectorField& u) {
  auto stride=strides(s);
  double rate=0;
  cells(s,[&](int i,int j,int k,size_t c) {
    Index pos{i,j,k};
    double out=0;
    for (int d=0;d<3;++d) {
      if (s.n(1)==1 && d==1) continue;
      double a=u[d][c],b=u[d][c+stride[d]];
      if (!std::isfinite(a) || !std::isfinite(b)) throw std::runtime_error("non-finite transport velocity");
      if (s.axisymmetric && d==0) {
        a*=s.lines[0][i]/centre(s,0,i);
        b*=s.lines[0][i+1]/centre(s,0,i);
      }
      out+=(std::max(0.,-a)+std::max(0.,b))/width(s,d,pos[d]);
    }
    rate=std::max(rate,out);
  });
  return rate;
}
} // namespace solar
