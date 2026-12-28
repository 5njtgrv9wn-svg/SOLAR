// Independent measures of cut cells, crossing shapes and a discrete curl.
#include "../driver/input.h"
#include "vof_exact.h"
#include <iomanip>
#include <iostream>

namespace {
using namespace solar;
Case box(int n,bool three=false,bool axis=false,bool stretch=false) {
  Case c;
  auto& s=c.setup; s.axisymmetric=axis;
  for (int d:{0,1,2}) {
    int count=d==1 && !three ? 1:n;
    for (int i=0;i<=count;++i) {
      double x=double(i)/count;
      s.lines[d].push_back(stretch?x*(.7+.3*x):x);
    }
  }
  s.flags.assign(s.size(),slip);
  s.patches.resize(16);
  for (int k=0;k<n;++k) for (int j=0;j<s.n(1);++j) for (int i=0;i<n;++i)
    s.flags[s.index(i,j,k)]=0;
  c.pressure=73.;
  return c;
}

State check(const char* title,const Case& c,double expected,double tolerance=1e-11) {
  const auto& s=c.setup;
  State q=initial_state(c);
  double sum=0;
  cells(s,[&](int i,int j,int k,size_t o){
    require(q.c[o]>=0 && q.c[o]<=1 && q.p[o]==c.pressure,"fraction bounds or pressure");
    sum+=q.c[o]*volume(s,i,j,k);
  });
  double err=std::abs(sum-expected);
  std::cout<<title<<" integral="<<sum<<" absErr="<<err<<std::endl;
  require(err<tolerance,std::string("volume of ")+title);
  return q;
}
void sphere_check() {
  for (bool three:{false,true}) {
    auto c=box(three?24:64,three);
    double r=.236;
    Shape h{Shape::Sphere}; h.a={.513,three?.47:43.,.409}; h.radius=r; h.first=true;
    c.shapes={h};
    auto q=check(three?"sphere":"disk",c,three?4*pi*r*r*r/3:pi*r*r);
    double err=0;
    int n=c.setup.n(0);
    cells(c.setup,[&](int i,int j,int k,size_t o){
      double x=i+.5-n*h.a[0],y=j+.5-n*h.a[1],z=k+.5-n*h.a[2];
      double v=three?vof_reference::sphere(x,y,z,n*r):vof_reference::disk(x,z,n*r);
      err=std::max(err,std::abs(v-q.c[o]));
    });
    std::cout<<"independent maximum cell error="<<err<<std::endl;
    require(err<(three?1e-7:2e-12),"cut-cell accuracy");
  }
  auto c=box(32,false,true,true);
  Shape h{Shape::Sphere}; h.a={0,0,.5}; h.radius=.25; h.first=true;
  c.shapes={h}; check("revolved sphere",c,4*pi/192);
  c.shapes[0].a[0]=.48; check("torus",c,2*pi*pi*.48/16);
  c.background=true; c.shapes[0].first=false;
  check("torus complement",c,pi-2*pi*pi*.48/16);
}
void cut_check() {
  auto c=box(16,true,false,true);
  Shape h{Shape::Halfspace}; h.a={1,0,0}; h.b={1,1,1}; h.first=true;
  c.shapes={h}; check("tetrahedron",c,1./6);
  c.shapes[0].b={-1,-1,-1}; check("tetrahedron complement",c,5./6);
  auto axis=box(32,false,true,true);
  h.b={1,0,1}; axis.shapes={h}; check("cone",axis,pi/3);
  h.type=Shape::Wave; h.z0=.44; h.amplitude=.21; h.wavelength=.25;
  axis.shapes={h}; check("cosine of revolution",axis,.44*pi);
  h.amplitude=-.21; h.wavelength=.63; axis.shapes={h};
  double k=2*pi/h.wavelength;
  check("off-period cosine",axis,.44*pi+2*pi*h.amplitude*(std::sin(k)/k+(std::cos(k)-1)/(k*k)));
  h.wavelength=1./128; h.amplitude=.9; h.z0=.5;
  c.shapes={h}; check("clipped high-frequency wave",c,.5);
  auto ripple=box(8);
  h.wavelength=.125; h.amplitude=.125; ripple.shapes={h};
  check("wave tangent to cell edges",ripple,.5);
  h.type=Shape::Cylinder; h.a={.15,.2,.21}; h.b={.82,.785,.747}; h.radius=.105;
  auto cylinder=[&](const char* label){
    c.shapes={h};
    check(label,c,pi*h.radius*h.radius*std::sqrt(length2(offset(h.a,h.b))),2e-9);
  };
  cylinder("oblique finite cylinder");
  std::swap(h.b,h.a); cylinder("reversed cylinder");
  h.b[2]=h.a[2]; cylinder("horizontal cylinder");
  h.b[1]=h.a[1]; cylinder("axis-aligned cylinder");
}
void overlay() {
  auto c=box(2,true);
  Shape cube{Shape::Box}; cube.a={.2,.2,.2}; cube.b={.8,.8,.8}; cube.first=true;
  Shape ball{Shape::Sphere}; ball.a={.5,.5,.5}; ball.radius=.1; ball.first=false;
  c.shapes={cube,ball};
  check("nested cut",c,.216-4*pi*.001/3,1e-9);
  c.shapes={ball,cube};
  check("order reversal",c,.216);
  Shape erase=cube; erase.a={.24,.24,.24}; erase.b={.61,.61,.61}; erase.first=false;
  c.shapes={cube,erase}; check("box difference",c,.216-.37*.37*.37);
  auto planar=box(3);
  Shape a{Shape::Sphere}; a.a={.4,0,.5}; a.radius=.2; a.first=true;
  Shape b=a; b.a[0]=.6;
  planar.shapes={a,b};
  check("overlapping disks",planar,.04*(2*pi-(2*pi/3-std::sqrt(3.)/2)),2e-9);
  auto solid=box(4,true);
  a.a[1]=b.a[1]=.5; solid.shapes={a,b};
  check("overlapping spheres",solid,.008*9*pi/4,2e-8);

  // The empty interval [0,0] must never cover a column centred at z=0.
  auto zero=box(1);
  zero.setup.lines[2]={-.5,.5};
  cube.a={0,0,-.5}; cube.b={.75,1,.5};
  erase=cube; erase.b[0]=.25; erase.first=false;
  zero.shapes={cube,erase};
  check("zero-centred overlay",zero,.5);

  // Both Gauss rules would miss the wedge with no interior breakpoints.
  Shape water{Shape::Halfspace}; water.a={0,0,.5}; water.b={0,0,1}; water.first=true;
  Shape air{Shape::Halfspace}; air.a={0,0,.48}; air.b={-.5,0,1};
  auto wedge=box(1);
  wedge.shapes={water,air};
  check("crossing planes",wedge,.0004);
  wedge.setup.axisymmetric=true;
  check("revolved wedge",wedge,2*pi*.0004*.04/3);
  auto prism=box(2,true);
  water.a[2]=.245; air.a[2]=.235; air.b={0,-.5,1};
  prism.shapes={water,air};
  check("thin wedge along y",prism,.0001);
  air.b={-.5,-.5,1}; prism.shapes={water,air};
  check("subcell tetrahedron",prism,.02*.02*.01/6);
  cube.b={.5,1,.245}; cube.a={0,0,0};
  prism.shapes={cube,air};
  check("subcell box and plane",prism,.02*.02*.01/6);
}
void velocity() {
  auto c=box(24,false,false,true);
  auto& s=c.setup; c.period=2;
  auto q=initial_state(c);
  auto reversed=q.u;
  vortex_velocity(c,2,reversed);
  double div=0;
  cells(s,[&](int i,int,int k,size_t o){
    auto h=s.index(i+1,0,k),v=s.index(i,0,k+1);
    double d=(q.u[0][h]-q.u[0][o])/width(s,0,i)+(q.u[2][v]-q.u[2][o])/width(s,2,k);
    div=std::max(div,std::abs(d));
    require(reversed[0][o]==-q.u[0][o] && reversed[2][o]==-q.u[2][o],"vortex reversal");
  });
  std::cout<<"vortex max |div|="<<div<<std::endl;
  require(div<1e-12,"discrete vortex divergence");
  for (bool stretch:{false,true}) {
    auto cube=box(16,true,false,stretch);
    cube.period=3;
    auto& grid=cube.setup;
    auto start=initial_state(cube);
    VectorField back;
    vortex_velocity(cube,3,back);
    auto st=strides(grid);
    double peak=0;
    cells(grid,[&](int i,int j,int k,size_t n) {
      Index pos{i,j,k};
      double total=0;
      for (int d=0;d<3;++d) {
        auto& u=start.u[d];
        total+=(u[n+st[d]]-u[n])/width(grid,d,pos[d]);
        require(back[d][n]==-u[n],"deformation reversal");
        if (pos[d]==0) require(u[n]==0,"low boundary flux");
        if (pos[d]+1==grid.n(d)) require(u[n+st[d]]==0,"high boundary flux");
      }
      peak=std::max(peak,std::abs(total));
    });
    auto p=grid.index(5,5,5);
    require(start.u[0][p]>.4 && start.u[1][p]<-.2 && start.u[2][p]<-.2,"deformation orientation");
    require(peak<1e-12,"3D discrete vortex divergence");
    std::cout<<"3D deformation stretched="<<stretch<<" max |div|="<<peak<<std::endl;
  }
  auto a=box(8,false,true);
  a.velocity={.25,0,-.15};
  auto& g=a.setup;
  for (int i=0;i<8;++i) {
    g.flags[g.index(i,0,8)]=inlet+16;
    g.flags[g.index(i,0,-1)]=outlet;
  }
  g.patches[8+2]=-.4;
  auto state=initial_state(a);
  require(state.u[2][g.index(0,0,8)]==-.4 && state.u[2][g.index(0,0,0)]==-.15,"boundary face");
  require(state.u[0][g.index(8,0,0)]==0,"closed face");
  require(close(safe_rate(g,state.u),8*(2*.25+.15)),"rate including radial volume factor");
}
}
int main() try {
  std::cout<<std::setprecision(12);
  sphere_check(); cut_check(); overlay(); velocity();
  std::cout<<"PASS initial\n";
} catch (const std::exception& e) {
  std::cerr<<"FAIL initial: "<<e.what()<<'\n';
  return 1;
}
