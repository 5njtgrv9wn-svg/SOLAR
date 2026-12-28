#include "shock_problem.h"
#include "../../fluids/fluid.hpp"

namespace solar::shock {
std::array<double,2> Problem::coefficients(double alpha) const {
  double a=alpha/(eos[0].gamma-1), b=(1-alpha)/(eos[1].gamma-1);
  return {a+b,a*eos[0].gamma*eos[0].pinf+b*eos[1].gamma*eos[1].pinf};
}
double Problem::pressure(const Fields& q,size_t k) const {
  auto [A,B]=coefficients(q[ALPHA][k]);
  double kinetic=0;
  for(int d=0;d<3;++d) kinetic+=q[MX+d][k]*q[MX+d][k];
  return (q[ENERGY][k]-B-.5*kinetic/(q[M1][k]+q[M2][k]))/A;
}
Fields Problem::initial() {
  const auto& s=c.setup;
  Fields q;
  for(auto& v:q) v.resize(s.size());
  // Integrate each listed material state, including its momentum and energy.
  // Repaint with one indicator at a time so a later region overwrites earlier
  // ones without summing overlapping areas twice. The last gets the complement.
  Field sum(s.size());
  for(size_t v=0;v<states.size();++v) {
    Field w;
    if(v+1<states.size()) {
      c.background=v==0;
      for(size_t m=0;m<c.shapes.size();++m) c.shapes[m].first=v==m+1;
      w=fraction_field(c);
    }
    cells(s,[&](int,int,int,size_t k) {
      double weight=v+1<states.size()?w[k]:1.-sum[k];
      require(weight>=-1.e-10,"inconsistent integrated region weights");
      weight=std::max(0.,std::min(weight,1.-sum[k]));
      sum[k]+=weight;
      for(int m=0;m<7;++m) q[m][k]+=weight*states[v][m];
    });
  }
  return q;
}
namespace {
Seven state(const Problem& problem,const Json& q) {
  keys(q,{"m1","m2","alpha1","velocity","pressure"},"compressible material state");
  double m=q.number("m1"),n=q.number("m2"),a=q.number("alpha1"),p=q.number("pressure"),rho=m+n;
  auto v=vector3(q.at("velocity"),"velocity");
  require(m>=0 && n>=0 && rho>0 && a>=0 && a<=1 && p>0,"require positive absolute pressure, density and admissible phase values");
  require((a==0)==(m==0) && (a==1)==(n==0),"absent phases need both zero volume and zero partial mass");
  for(int d=0;d<3;++d) require(problem.c.setup.n(d)>1 || v[d]==0,"velocity points out of the solved plane");
  auto [A,B]=problem.coefficients(a);
  double energy=A*p+B+.5*rho*length2(v);
  require(std::isfinite(energy),"initial energy overflow");
  return {m,n,rho*v[0],rho*v[1],rho*v[2],energy,a};
}
} // namespace
Problem problem(const fs::path& file,const fs::path& grid,const fs::path& db,bool gpu,bool single) {
  Problem r;
  auto& c=r.c;
  c.source=read_text(file.string());
  const auto j=JsonParser(c.source).parse();
  keys(j,{"name","grid","mode","fluids","eos","initial","t_end","dt_max","max_steps","cfl","order","output","reference"},"compressible case");
  require(j.text("mode")=="compressible","expected mode compressible");
  c.name=j.text("name"); identifier(c.name);
  c.geometry=j.text("grid"); identifier(c.geometry);
  auto& fluids=j.at("fluids");
  require(fluids.type==Json::Array && fluids.arr.size()==2,"expected two compressible fluids");
  for(int i=0;i<2;++i) {
    c.fluids[i]=fluids.arr[i].str; identifier(c.fluids[i]);
  }
  require(c.fluids[0]!=c.fluids[1],"choose two distinct fluid ids");
  if(j.has("eos")) keys(j.at("eos"),{c.fluids[0],c.fluids[1]},"equations of state");
  for(int i=0;i<2;++i) {
    auto& id=c.fluids[i];
    if(j.has("eos") && j.at("eos").has(id)) {
      const auto& e=j.at("eos").at(id);
      keys(e,{"gamma","p_inf"},id+".eos");
      r.eos[i]={e.number("gamma"),e.number("p_inf")};
      r.explicit_eos[i]=true;
    } else {
      const auto f=load(id,db.string());
      require(f.has_eos && f.eos.b==0 && f.eos.q==0,
              id+": supply a documented ideal or zero-offset stiffened EOS in the case");
      r.eos[i]={f.eos.gamma,f.eos.p_inf};
    }
    require(r.eos[i].gamma>1 && r.eos[i].pinf>=0,"invalid gamma or stiffening pressure");
    require(r.eos[i].pinf==0 || !single,"use CPU double precision for stiffened gas");
  }
  for(int i=0;i<2;++i)
    if(r.eos[i].pinf>0) require(r.eos[1-i].pinf==0 && r.eos[i].gamma>=r.eos[1-i].gamma,
      "use one stiffened liquid with gamma >= gas gamma and one ideal gas");
  r.order=pos_int(number(j,"order",2)); require(r.order<=2,"order must be 1 or 2");
  c.t_end=j.number("t_end"); c.dt_cap=number(j,"dt_max",c.t_end);
  c.cfl=number(j,"cfl",.4); c.max_steps=pos_int(number(j,"max_steps",1.e6));
  require(c.t_end>0 && c.dt_cap>0 && c.cfl>0 && c.cfl<=.5,"check t_end, dt_max and cfl in (0,0.5]");
  Json empty; empty.type=Json::Object;
  read_grid(c,grid,empty);
  auto& s=c.setup;
  s.single=single; s.gpu=gpu;
  require(s.n(0)>1 && (s.n(2)>1 || s.n(1)==1) && size_t(s.n(0))*s.n(1)*s.n(2)==c.count,
          "compressible solver requires a full box along x, x-z or x-y-z");
  for(int d=0;d<3;++d) {
    double h=uniform_width(s,d);
    for(int i=0;i<s.n(d);++i) require(std::abs(width(s,d,i)/h-1)<1.e-9,"HLLC requires uniform spacing in each direction");
  }
  const auto& init=j.at("initial");
  keys(init,{"background","regions"},"initial");
  r.states.push_back(state(r,init.at("background")));
  const auto& regions=init.at("regions");
  require(regions.type==Json::Array,"initial.regions must be an array");
  for(const auto& region:regions.arr) {
    keys(region,{"shape","state"},"region");
    Json target=region.at("shape");
    require(!target.has("fluid"),"use the region state to set both fluid amounts");
    auto& label=target.obj["fluid"]; label.type=Json::String; label.str=c.fluids[0];
    c.shapes.push_back(shape(c,target));
    r.states.push_back(state(r,region.at("state")));
  }
  auto& output=j.at("output");
  keys(output,{"every","history_every","probes","centerline_every","centerline_jk"},"output");
  output_spec(c,j,output);
  if(output.has("centerline_every")) {
    r.line_interval=output.number("centerline_every");
    require(r.line_interval>0,"centerline_every requires a positive interval");
  }
  if(output.has("centerline_jk")) {
    const auto& indices=output.at("centerline_jk");
    require(r.line_interval>0 && indices.type==Json::Array && indices.arr.size()==2,
            "centerline_jk requires [j,k] and centerline_every");
    for(int d=0;d<2;++d) {
      const auto& v=indices.arr[d];
      require(v.type==Json::Number && v.num>=0 && v.num<s.n(d+1) && v.num==std::floor(v.num),
              "centerline_jk requires zero-based cell indices within the grid");
      r.line_jk[d]=int(v.num);
    }
  }
  return r;
}
} // namespace solar::shock
