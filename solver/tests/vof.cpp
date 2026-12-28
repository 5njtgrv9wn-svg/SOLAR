// Independent cut geometry, finite-volume budgets, capillary balance and mesh
// refinement. No reference data, mesh generator or fluid database required.
#include "../lowspeed/backend.h"
#include "../lowspeed/sweeps.h"
#include "../driver/contract.h"
#include "vof_exact.h"
#include "../base/kernel.h"
#include <cstdio>
#include <numbers>
#include <random>
#include <string_view>
namespace exact_tests {
using namespace std;
using real = double;
using Args = ArgsOf<real>;
#include "../lowspeed/flow.h"
#include "../lowspeed/vof.h"
}
namespace {
constexpr double pi = std::numbers::pi;
double sq(double x) { return x*x; }
void require(bool pass, const std::string& msg) {
  if (!pass) throw std::runtime_error(msg);
}

// Independent reference. Integrate the axial fill exactly by Gauss quadrature
// between crossings with the top and bottom edges. x is the radial coordinate.
double radial(double x, double z, double p, double b) {
  std::vector<double> split{0, 1};
  if (x > 0) for (double q : {p/x, (p-z)/x}) if (q > 0 && q < 1) split.push_back(q);
  std::sort(split.begin(), split.end());
  double sum = 0;
  for (size_t i = 1; i < split.size(); ++i) {
    double a = (split[i] + split[i-1])/2, h = (split[i] - split[i-1])/2;
    for (double t : {a - h/std::sqrt(3.), a + h/std::sqrt(3.)}) {
      double f = z > 0 ? std::clamp((p-x*t)/z, 0., 1.) : double(p > x*t);
      sum += h * f * (1 + b*(t-.5));
    }
  }
  return sum;
}

// Inclusion-exclusion for a cube cut by a plane, used only with well
// conditioned unequal coefficients. This is separate from the solver's
// antiderivative evaluated along its largest component.
double cube(double x, double y, double z, double p) {
  double sum = 0;
  for (int i : {0,1}) for (int j : {0,1}) for (int k : {0,1}) {
    double v = std::max(0., p-i*x-j*y-k*z);
    sum += (1-2*((i+j+k)%2))*v*v*v;
  }
  return sum/(6*x*y*z);
}
void geometry() {
  using namespace exact_tests;
  std::mt19937 gen(19);
  std::uniform_real_distribution<> val(0,1);
  double err = 0;
  for (int l = 0; l < 1600; ++l) {
    double a = .2 + val(gen), b = .2 + val(gen), d = .2 + val(gen), p = val(gen)*(a+b+d);
    VofVec n = {{a,b,d}};
    err = std::max(err, std::abs(vof_cut(n,p,0)-cube(a,b,d,p)));
    if (l%2) {
      if (l%5 == 1) a = 0;
      if (l%5 == 2) d = 0;
      b = 0;
    }
    double beta = b ? 0 : 2*val(gen);
    for (int sign : {-1,1}) {
      p = val(gen)*(a+b+d);
      if (!b) err = std::max(err, std::abs(vof_square(a,d,p,sign*beta)-radial(a,d,p,sign*beta)));
      n = {{sign*a, -b, d}};
      double C = val(gen), w = .05 + .9*val(gen);
      for (int axis : {0,1,2}) {
        if (!b && axis == 1) continue;
        double lo = vof_swept(n,C,w,axis,false,beta), hi = vof_swept(n,C,1-w,axis,true,beta);
        require(lo >= 0 && lo <= 1 && hi >= 0 && hi <= 1, "cut outside [0,1]");
        err = std::max(err,std::abs(w*lo + (1-w)*hi - C));
      }
    }
  }
  std::printf("cut geometry and complementary slabs, maximum absolute error %.4g\n",err);
  require(err < 2e-13, "plane inversion or swept volume");
}

template<class T> struct Grid {
  Device<T>& dev;
  ArgsOf<T> A;
  int n, ny, count;
  Buffer geo, pv, fl, C, Cn, C0, U[3], F, M, m0, m1, dil, K, kap;
  Grid(Device<T>& d, int size, bool three = false, bool axis = false, bool periodic = false)
      : dev(d), n(size), ny(three?n:1), count((n+6)*(ny+6)*(n+6)) {
    A.n[0]=n; A.n[1]=ny; A.n[2]=n;
    for (int a=0; a<3; ++a) A.i[a] = periodic && (three || a != 1);
    A.i[3]=!three; A.i[4]=axis; A.i[5]=n+6;
    A.r[0]=1000; A.r[1]=1; A.r[4]=T(.25/n); A.r[8]=1;
    geo=dev.reals(8*(n+6)); pv=dev.reals(24); fl=dev.ints(count);
    for (Buffer* p : {&C,&Cn,&C0,&U[0],&U[1],&U[2],&F,&M,&m0,&m1,&dil,&K,&kap}) *p=dev.reals(count);
    for (int q=-3; q<n+3; ++q) {
      for (int a=0;a<6;++a) geo.as<T>()[a*(n+6)+q+3]=T(1./n);
      geo.as<T>()[6*(n+6)+q+3]=axis?T((q+.5)/n):T(1);
      geo.as<T>()[7*(n+6)+q+3]=axis?T(double(q)/n):T(1);
    }
    for (int k=-3;k<n+3;++k) for (int j=-3;j<ny+3;++j) for (int i=-3;i<n+3;++i) {
      int f=0;
      if (i<0 || i>=n || j<0 || j>=ny || k<0 || k>=n) {
        f = periodic ? T_COPY : T_SLIP;
        if (!periodic && k<0) f=T_WALL+16;
      }
      fl.as<int>()[ID(i,j,k)]=f;
    }
  }
  template<class Fun> void each(Fun f) const {
    for (int k=0;k<n;++k) for (int j=0;j<ny;++j) for (int i=0;i<n;++i) f(i,j,k,ID(i,j,k));
  }
  void run(const char* name, std::initializer_list<Buffer> buf, int extra = 0) {
    dev.run(name,A,buf,n+extra,ny+extra,n+extra);
  }
  void ghost(Buffer x, int mode) {
    for (int a=0;a<3;++a) {
      A.i[6]=a; A.i[7]=mode;
      dev.run("ghosts",A,{x,fl,pv},(a==0?ny:n)+6,(a==2?ny:n)+6,6);
    }
  }
  void curvature(int a) {
    ghost(C,3); run("vof_curvature",{C,fl,geo,pv,K}); ghost(K,4);
    A.i[6]=a; run("vof_face",{C,fl,geo,K,kap},1); dev.wait();
  }
  void step(int l, bool check) {
    run("copy",{C,C0});
    int dims=ny == 1 ? 2 : 3;
    for (int sweep=0;sweep<dims;++sweep) {
      int a=solar::sweep_index(dims,l,sweep);
      if (a==1 && dims==2) a=2;
      ghost(C,3); A.i[6]=a;
      run("vof_flux",{C,U[a],fl,geo,pv,F,M},1);
      run("vof_update",{C,C0,U[a],fl,geo,F,Cn,m0,m1,dil});
      if (check) {
        dev.wait();
        int s=STR(a);
        each([&](int,int,int,int o){
          double v = Cn.as<T>()[o];
          require(v>=0 && v<=1,"unbounded C");
          double err = double(m1.as<T>()[o]) - m0.as<T>()[o] + M.as<T>()[o+s] - M.as<T>()[o] - dil.as<T>()[o];
          require(std::abs(err)*n*n*n/1000 < 24*std::numeric_limits<T>::epsilon(),"local mass balance");
        });
      }
      std::swap(C,Cn);
    }
  }
};
using vof_reference::disk;
using vof_reference::sphere;

template<class T> double capillary(Device<T>& d, int size, bool three, bool axis, bool bubble) {
  Grid<T> g(d,size,three,axis);
  int n=g.n;
  double R=.271*n, target=(bubble?-1:1)*(three||axis?2.:1.)*n/R;
  g.each([&](int i,int j,int k,int c) {
    double x=i+.5-(axis?0:.473*n), z=k+.5-.516*n;
    double v=three?sphere(x,j+.5-.502*n,z,R):disk(x,z,R,axis);
    g.C.template as<T>()[c]=T(bubble?1-v:v);
  });
  g.curvature(0);
  double rms=0, mx=0; int count=0;
  g.each([&](int,int,int,int c){
    double v=g.C.template as<T>()[c], K=g.K.template as<T>()[c];
    if (v<=1e-7 || v>=1-1e-7) return;
    double err=std::abs(K/target-1);
    rms+=err*err; mx=std::max(mx,err); ++count;
  });
  require(count>0,"no mixed cells");
  rms=std::sqrt(rms/count);
  std::printf("%s %s %s N=%d relative curvature rms %.5g max %.5g\n",d.name(),three?"sphere":axis?"axisym":"circle",bubble?"bubble":"drop",n,rms,mx);
  // An analytically constant curvature and p=sigma*K*C must cancel face by
  // face at density ratio 1000. Use powers of two for an exact binary test.
  g.each([&](int,int,int,int c){
    T v=g.C.template as<T>()[c];
    g.K.template as<T>()[c]=8;
    g.F.template as<T>()[c]=8*v;
    g.M.template as<T>()[c]=1000*v+(1-v);
  });
  for (int a : {0,1,2}) {
    if (a==1 && !three) continue;
    g.A.i[6]=a;
    g.run("vof_face",{g.C,g.fl,g.geo,g.K,g.kap},1);
    g.run("forces",{g.U[a],g.fl,g.geo,g.M,g.F,g.C,g.kap,g.pv});
    d.wait();
    g.each([&](int,int,int,int c){ require(g.U[a].template as<T>()[c]==0,"capillary balance"); });
  }
  require(std::isfinite(rms) && mx<.30, "outlying curvature");
  return rms;
}

// Revolve r²/a² + z²/b² = 1. The annular area inside each axial slice,
// divided by pi, is the difference of two positive quadratic parts.
double spheroid_fraction(double a,double b,double r0,double r1,double z0,double z1) {
  if (sq(r1/a)+std::max(sq(z0/b),sq(z1/b))<=1) return 1;
  auto integral=[&](double r) {
    if (r>=a) return 0.;
    double z=b*std::sqrt(1-sq(r/a));
    double lo=std::max(z0,-z), hi=std::min(z1,z);
    if (hi<=lo) return 0.;
    // Mean of z² on the clipped interval is midpoint² + width²/12.
    return (hi-lo)*(sq(a)-sq(r)-sq(a/b)*(sq(.5*(hi+lo))+sq(hi-lo)/12));
  };
  return std::clamp((integral(r0)-integral(r1))/((sq(r1)-sq(r0))*(z1-z0)),0.,1.);
}

struct CurvatureError {
  double sum=0, peak=0;
  int count=0;
  void add(double k,double exact) {
    require(std::isfinite(k) && k*exact>0,"spheroid curvature sign");
    double error=std::abs(k/exact-1);
    sum+=sq(error); peak=std::max(peak,error); ++count;
  }
  double rms() const { return std::sqrt(sum/count); }
};

template<class T> void spheroids(Device<T>& dev) {
  double previous_cell[2][2]{}, previous_face[2][2]{};
  for (int n:{32,64,128}) {
    Grid<T> g(dev,n,false,true);
    const double h=1./n, centre=.517;
    const auto& A=g.A;
    const int sz=SXY;
    auto C=g.C.template as<T>();
    for (bool oblate:{false,true}) for (bool bubble:{false,true}) {
      double a=oblate?.325:.245, b=oblate?.245:.325, volume=0;
      g.each([&](int i,int,int k,int c) {
        double r=i*h,z=k*h-centre;
        double v=spheroid_fraction(a,b,r,r+h,z,z+h);
        C[c]=T(bubble?1-v:v);
        volume+=(bubble?1.-C[c]:double(C[c]))*(sq(r+h)-sq(r))*h;
      });
      require(std::abs(volume/(4*sq(a)*b/3)-1)<(sizeof(T)==4?1e-7:1e-12),"spheroid volume");
      // For r=a sin(theta), z=b cos(theta), evaluate both principal
      // curvatures at the exact graph crossing, including the polar limit.
      auto curvature=[&](bool radial,double r,double z) {
        double cos2=radial?sq(z/b):1-sq(r/a);
        require(cos2>=0 && cos2<=1,"spheroid column misses the surface");
        double L=std::sqrt(sq(a)*cos2+sq(b)*(1-cos2));
        return (bubble?-1:1)*(a*b/(L*L*L)+b/(a*L));
      };
      g.curvature(0);
      CurvatureError cell,face;
      g.each([&](int i,int,int k,int c) {
        if (C[c]<=1e-7 || C[c]>=1-1e-7) return;
        // A radial height samples r(z_c), an axial height z(r_c). Match
        // the [1,2,1] gradient ranking without using a reconstructed height
        // or normal. At the axis only the polar graph is needed here.
        auto jump=[&](int s,int t) {
          return std::abs((C[c-s-t]-C[c+s-t])+2*(C[c-s]-C[c+s])+(C[c-s+t]-C[c+s+t]));
        };
        bool radial=i>0 && jump(1,sz)>=jump(sz,1);
        cell.add(g.K.template as<T>()[c],curvature(radial,(i+.5)*h,(k+.5)*h-centre));
      });
      // Check the actual staggered coefficient at every centre-to-centre
      // segment cut by the surface. Use the intersection on that segment,
      // independent of the graphs in the two cells, even at graph switches.
      for (int d:{0,2}) {
        if (d==2) {
          g.A.i[6]=d;
          g.run("vof_face",{g.C,g.fl,g.geo,g.K,g.kap},1);
          dev.wait();
        }
        int hits=0;
        g.each([&](int i,int,int k,int c) {
          if ((d==0?i:k)==0) return;
          double r=(i+.5)*h,z=(k+.5)*h-centre;
          auto inside=[&](double x,double y){ return sq(x/a)+sq(y/b)<=1; };
          if (inside(r,z)==inside(r-(d==0?h:0),z-(d==2?h:0))) return;
          face.add(g.kap.template as<T>()[c],curvature(d==0,r,z));
          ++hits;
        });
        require(hits>0,"spheroid has no crossed faces");
      }
      require(cell.count>0,"spheroid has no mixed cells");
      double& pc=previous_cell[oblate][bubble];
      double& pf=previous_face[oblate][bubble];
      std::printf("%s %s %s N=%d curvature %d cells rms %.6g max %.6g, %d faces rms %.6g max %.6g\n",
        dev.name(),oblate?"oblate":"prolate",bubble?"bubble":"drop",n,
        cell.count,cell.rms(),cell.peak,face.count,face.rms(),face.peak);
      // Cell values approximate a fixed column crossing. Face interpolation
      // can displace that point by O(h), so require monotone face refinement.
      if (n>32) require(2*cell.rms()<pc && face.rms()<pf,"spheroid curvature convergence");
      if (n==128) require(cell.rms()<.01 && cell.peak<.05 && face.rms()<.03 && face.peak<.10,
                         "spheroid curvature accuracy");
      pc=cell.rms(); pf=face.rms();
    }
  }
}

template<class T> void contact(Device<T>& d, bool three, double degrees) {
  Grid<T> g(d,24,three);
  double angle=degrees*pi/180;
  double nx=std::sin(angle)*(three?.8:1.),ny=std::sin(angle)*(three?.6:0),nz=std::cos(angle);
  g.pv.template as<T>()[8+5]=T(nz);
  g.each([&](int i,int j,int k,int c){
    double b=(12.3-i)*nx+(12.2-j)*ny-k*nz-std::min(0.,nz);
    double f=b<=0?0:b>=nx+ny+std::abs(nz)?1:three?cube(nx,ny,std::abs(nz),b):radial(nx,std::abs(nz),b,0);
    g.C.template as<T>()[c]=T(std::clamp(f,0.,1.));
  });
  g.curvature(0);
  double err=0; int count=0;
  g.each([&](int i,int j,int k,int c){
    if (k || i<6 || i>18 || (three && (j<6 || j>18))) return;
    double v=g.C.template as<T>()[c];
    if (v<=1e-5 || v>=1-1e-5) return;
    err=std::max(err,std::abs(double(g.K.template as<T>()[c])/g.n));
    ++count;
  });
  std::printf("%s contact %s %.0f deg max |kappa*h| %.4g\n",d.name(),three?"3D":"2D",degrees,err);
  require(count>0 && err<128*std::numeric_limits<T>::epsilon(),"flat interface at prescribed wall angle");
}

// A cone cuts two cylindrical walls. The inner wall is at h/2, placing the
// ghost centre exactly on the axis. Its volume measure must be reflected.
template<class T> void annulus(Device<T>& d) {
  Grid<T> g(d,24,false,true);
  const int n=g.n;
  const double nr=1/std::sqrt(5.);
  for (int q=-3;q<n+3;++q) {
    g.geo.template as<T>()[6*(n+6)+q+3]=T(double(q+1)/n);
    g.geo.template as<T>()[7*(n+6)+q+3]=T((q+.5)/n);
  }
  g.pv.template as<T>()[8+5]=T(nr);
  g.pv.template as<T>()[16+5]=T(-nr);
  g.each([&](int i,int,int k,int c){
    if (i==0) g.fl.template as<int>()[c-1]=T_WALL+16;
    if (i==n-1) g.fl.template as<int>()[c+1]=T_WALL+32;
    g.C.template as<T>()[c]=T(radial(.5,1,17.55-.5*i-k,1./(i+1)));
  });
  g.curvature(2);
  double err=0;
  int count=0;
  g.each([&](int i,int,int,int c){
    double v=g.C.template as<T>()[c];
    if ((i!=0 && i!=n-1) || v<=1e-5 || v>=1-1e-5) return;
    double k=double(g.K.template as<T>()[c])/n;
    require(std::isfinite(k),"non-finite curvature at annular contact");
    err=std::max(err,std::abs(k-nr/(i+1)));
    ++count;
  });
  std::printf("%s annular cone max curvature error times h %.4g\n",d.name(),err);
  require(count>=2 && err<128*std::numeric_limits<T>::epsilon(),"annular contact angle");
}

template<class T> double transport(Device<T>& d, int size, bool vortex, bool three=false) {
  Grid<T> g(d,size,three,false,!vortex);
  int n=g.n;
  std::vector<T> start(g.count);
  double initial=0;
  g.each([&](int i,int j,int k,int c) {
    double x=i+.5-.5*n, z=k+.5-(vortex?.75:.42)*n;
    T f=T(three?sphere(x,j+.5-.46*n,z,.19*n):disk(x,z,.15*n));
    start[c]=g.C.template as<T>()[c]=f;
    initial+=f;
  });
  int steps=vortex?8*n:three?8*n:4*n;
  g.A.r[4]=T((vortex?2.:1.)/steps);
  if (!vortex) {
    for (int a=0;a<3;++a)
      std::fill_n(g.U[a].template as<T>(),g.count,T(a==0?1:-1));
  }
  for (int l=0;l<steps;++l) {
    if (vortex) {
      // Exact time integral of the cosine and a discrete curl. The face
      // volume sum vanishes to roundoff, including at the closed walls.
      d.wait();
      double scale=n/std::pow(pi,2)*steps*(std::sin(pi*(l+1)/steps)-std::sin(pi*l/steps));
      std::vector<double> f(n+1);
      for (int i=1;i<n;++i) f[i]=sq(std::sin(pi*i/n));
      g.each([&](int i,int,int k,int c) {
        g.U[0].template as<T>()[c]=T(scale*f[i]*(f[k+1]-f[k]));
        g.U[2].template as<T>()[c]=T(-scale*f[k]*(f[i+1]-f[i]));
      });
    }
    g.step(l,l<2 || l==steps/2);
  }
  d.wait();
  double mass=0, err=0;
  g.each([&](int,int,int,int c){
    double f=g.C.template as<T>()[c];
    require(f>=0 && f<=1,"transport outside [0,1]");
    mass+=f; err+=std::abs(f-start[c]);
  });
  err/=double(n)*g.ny*n;
  double drift=std::abs(mass-initial)/initial;
  std::printf("%s %s N=%d L1 %.6g relative volume error %.5g\n",d.name(),vortex?"vortex T=2":three?"translation 3D":"translation 2D",n,err,drift);
  require(drift < (sizeof(T)==4?2e-5:1e-11),"nonconservative transport");
  return err;
}

// Closed revolved domain, stretched radial grid. A stream function given
// at the four corners defines exactly conservative r*u and r*w fluxes.
template<class T> void axis_sweep(Device<T>& dev) {
  constexpr int n=32;
  Grid<T> g(dev,n,false,true);
  auto radius=[](int i){ double x=double(i)/n; return x*(.75+.25*x); };
  auto psi=[&](int i,int k){
    if (i==0 || i==n || k==0 || k==n) return 0.;
    return sq(radius(i))*sq(1-radius(i))*sq(std::sin(pi*k/n));
  };
  for (int i=-3;i<n+3;++i) {
    int k=std::clamp(i,0,n-1);
    double dr=radius(k+1)-radius(k);
    double r=i<0 ? i*dr : i>=n ? 1+(i-n)*dr : radius(i);
    auto table=g.geo.template as<T>();
    table[i+3]=T(dr);
    table[n+6+i+3]=T(k==0 || i>=n ? dr : (radius(k+1)-radius(k-1))/2);
    table[6*(n+6)+i+3]=T(r+dr/2);
    table[7*(n+6)+i+3]=T(r);
  }
  auto volume=[&](){
    double sum=0;
    g.each([&](int i,int,int,int c){
      sum+=double(g.C.template as<T>()[c])*(sq(radius(i+1))-sq(radius(i)));
    });
    return sum;
  };
  g.each([&](int i,int,int k,int c){
    double r=radius(i), area=(sq(radius(i+1))-r*r)/2;
    // A vertical cylinder aligned with the axis, with a partially cut rim.
    g.C.template as<T>()[c]=T(std::clamp((sq(.42)-r*r)/(2*area),0.,1.));
    g.U[0].template as<T>()[c]=T(i?(psi(i,k+1)-psi(i,k))*n/r:0.);
    g.U[2].template as<T>()[c]=T((psi(i,k)-psi(i+1,k))/area);
  });
  g.A.r[4]=T(.125/n);
  double first=volume();
  for (int l=0;l<64;++l) g.step(l,l<2);
  dev.wait();
  double drift=std::abs(volume()/first-1);
  std::printf("%s stretched axisymmetric relative volume error %.5g\n",dev.name(),drift);
  require(drift < (sizeof(T)==4?1e-6:1e-12),"axisymmetric conservation");
}

// Couple the actual VOF, capillary and variable-density pressure kernels,
// starting with zero pressure. A constant-curvature substitution would mask
// errors in both the choice of normals and interpolation at the faces.
void laplace(bool three, bool axis, bool gpu) {
  int n=three?32:48, ny=three?n:1;
  solar::Setup s;
  s.axisymmetric=axis; s.gpu=gpu; s.single=gpu;
  for (int a : {0,1,2}) for (int i=0;i<=(a==1?ny:n);++i) s.lines[a].push_back(double(i)/n);
  s.flags.assign(s.size(),T_SLIP); s.patches.resize(8);
  s.sigma=1; s.rho={1000,1};
  solar::State state; state.resize(s.size());
  double radius=.27, dp=(three || axis ? 2.:1.)/radius;
  for (int k=0;k<n;++k) for (int j=0;j<ny;++j) for (int i=0;i<n;++i) {
    auto c=s.index(i,j,k);
    double x=i+.5-(axis?0:.5*n), z=k+.5-.5*n;
    state.c[c]=three?sphere(x,j+.5-.5*n,z,radius*n):disk(x,z,radius*n,axis);
    s.flags[c]=0;
  }
  auto sim=solar::make_stepper(s);
  sim->initialize(state);
  double dt=.15*std::sqrt(1001./(2*pi*n*n*n));
  double div=0;
  for (int l=0;l<4;++l) {
    auto stats=sim->step(dt);
    div=std::max(div,stats.max_divergence);
  }
  sim->download(state);
  double jump=state.p[s.index(axis?0:n/2,ny/2,n/2)]-state.p[s.index(n-1,ny/2,n-1)];
  double err=std::abs(jump/dp-1), speed=0;
  for (auto& u:state.u) for (double v:u) speed=std::max(speed,std::abs(v));
  std::printf("%s %s Young-Laplace relative pressure error %.5g max |u| %.5g max |div| %.5g\n",
    gpu?"gpu":"cpu",three?"sphere":axis?"axisym":"circle",err,speed,div);
  require(err<.03 && speed<.002 && div<(gpu?.02:1e-5),"coupled capillary step");
}

template<class T> void check(Device<T>& dev) {
  static constexpr int orders[][3]={{0,1,2},{2,1,0},{1,2,0},{0,2,1},{2,0,1},{1,0,2}};
  for (int step=0;step<12;++step) {
    for (int d=0;d<3;++d) require(solar::sweep_index(3,step,d)==orders[step%6][d],"3D sweep order");
    for (int d=0;d<2;++d) require(solar::sweep_index(2,step,d)==(d+step)%2,"2D sweep order");
  }
  bool fp32=sizeof(T)==4;
  axis_sweep(dev);
  annulus(dev);
  spheroids(dev);
  for (double theta : {45.,60.,90.,120.,135.}) contact(dev,false,theta);
  for (double theta : {60.,120.}) contact(dev,true,theta);
  for (int kind : {0,1,2}) {
    int n=kind==2?20:48;
    double a=capillary(dev,n,kind==2,kind==1,false);
    double b=capillary(dev,2*n,kind==2,kind==1,true);
    require(a>2.5*b && b<.01,"curvature convergence");
  }
  for (bool vortex : {false,true}) {
    double a=transport(dev,32,vortex), b=transport(dev,64,vortex);
    require(a>2*b && b<.005,"transport convergence");
    if (!fp32) {
      double c=transport(dev,128,vortex);
      require(b>2*c && c<.002,"fine-grid transport convergence");
    }
  }
  require(transport(dev,20,false,true)<.015,"3D translation");
}
}
int main(int argc, char** argv) {
  try {
    geometry();
    auto cpu=solar::cpu_double();
    check(*cpu);
    auto single=solar::device_float(argc>1 && std::string_view(argv[1])=="--metal");
    check(*single);
    for (int k=0;k<3;++k) laplace(k==2,k==1,argc>1 && std::string_view(argv[1])=="--metal");
    std::puts("PASS vof");
  } catch (const std::exception& e) {
    std::fprintf(stderr,"FAIL vof: %s\n",e.what());
    return 1;
  }
}
