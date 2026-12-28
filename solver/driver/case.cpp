#include "input.h"
#include "../../fluids/fluid.hpp"
#include <cctype>
#include <limits>
namespace solar {
void identifier(const std::string& s) {
  require(!s.empty() && s.size()<=120 && std::all_of(s.begin(),s.end(),[](unsigned char c) {
    return std::isalnum(c) || c=='_' || c=='-';
  }),"invalid name: "+s);
}
int pos_int(double v) {
  require(v>0 && v<=1e9 && v==std::floor(v),"expected a positive integer up to 1e9");
  return int(v);
}
static void properties(Case& c,const Json& j,const fs::path& db) {
  auto& s=c.setup;
  auto& ids=j.at("fluids");
  require(ids.type==Json::Array && ids.arr.size()==2,"this low-speed integrator requires exactly two fluids");
  for (int i=0;i<2;++i) {
    c.fluids[i]=ids.arr[i].str;
    identifier(c.fluids[i]);
  }
  require(c.fluids[0]!=c.fluids[1],"choose distinct fluid ids");
  if(j.has("overrides")) keys(j.at("overrides"),{c.fluids[0],c.fluids[1]},"overrides");
  for (int i=0;i<2;++i) {
    auto& id=c.fluids[i];
    Json empty; empty.type=Json::Object;
    const Json& o=j.has("overrides") && j.at("overrides").has(id) ? j.at("overrides").at(id) : empty;
    keys(o,{"rho","mu"},"overrides."+id);
    if (o.has("rho")) s.rho[i]=o.number("rho");
    if (o.has("mu")) {s.mu[i]=o.number("mu"); c.mu_model[i]="case constant";}
    if (!o.has("mu") || !o.has("rho")) {
      Fluid f=load(id,db.string());
      require(f.id==id,"database fluid id mismatch");
      if (!o.has("rho")) s.rho[i]=f.rho(c.temperature,c.p_abs);
      if (!o.has("mu")) {
        const auto& model=f.get("viscosity");
        c.mu_model[i]=model.name;
        if (model.depends_on_shear()) {
          double hi=model.shear_hi>0 ? model.shear_hi : 1e6;
          double lo=model.shear_lo>0 ? model.shear_lo : std::min(1e-6,hi*.5);
          require(0<lo && lo<hi,"invalid shear table bounds");
          auto table=make_mu_table(f,c.temperature,c.temperature,c.p_abs,lo,hi);
          require(table.head.nT==1 && table.head.max_error<=.001,"viscosity table outside tolerance");
          auto& law=s.shear[i];
          law.log_mu.assign(table.values.begin(),table.values.end());
          law.log_g0=table.head.lng0; law.inv_dlog_g=table.head.inv_dlng;
          s.mu[i]=f.mu(c.temperature,c.p_abs,lo);
          c.shear_limit[i]=hi; c.table_error[i]=table.head.max_error;
          c.warnings.push_back(id+": viscosity table uses endpoint values below "+std::to_string(lo)+" and above "+std::to_string(hi)+" 1/s");
        } else s.mu[i]=f.mu(c.temperature,c.p_abs);
      }
      for (auto& prop:f.clamped) c.warnings.push_back(id+": "+prop+" evaluated at database range limit");
    }
    require(s.rho[i]>0 && std::isfinite(s.rho[i]) && s.mu[i]>=0 && std::isfinite(s.mu[i]),id+": invalid density or viscosity");
  }
  require((s.mu[0]==0)==(s.mu[1]==0),"zero viscosity requires an inviscid pair");
  auto a=c.fluids[0], b=c.fluids[1];
  if (j.has("sigma")) {
    auto& m=j.at("sigma");
    keys(m,{a+"|"+b,b+"|"+a},"sigma");
    require(m.obj.size()==1,"sigma needs exactly one pair");
    s.sigma=m.number(m.obj.begin()->first);
  } else {
    auto p=pair(a,b,db.string());
    s.sigma=p.sigma(c.temperature);
    if (!p.clamped.empty()) c.warnings.push_back("surface tension evaluated at database range limit");
  }
  require(s.sigma>=0 && std::isfinite(s.sigma),"invalid surface tension");
}
Shape shape(const Case& c,const Json& q) {
  Shape h{};
  h.first=c.fluid(q.text("fluid"))==0;
  auto t=q.text("type");
  auto vec=[&](const std::string& k){return vector3(q.at(k),k);};
  if(t=="sphere") {
    keys(q,{"fluid","type","center","radius"},"sphere");
    h.type=Shape::Sphere; h.a=vec("center"); h.radius=q.number("radius");
    require(h.radius>0,"expected positive sphere radius");
  } else if (t=="box") {
    keys(q,{"fluid","type","min","max"},"box");
    h.type=Shape::Box; h.a=vec("min"); h.b=vec("max");
    for(int d=0;d<3;++d)
      if(d!=1 || c.setup.n(1)!=1) require(h.a[d]<h.b[d],"invalid box bounds");
  } else if (t=="halfspace") {
    keys(q,{"fluid","type","point","normal"},"halfspace");
    h.type=Shape::Halfspace; h.a=vec("point"); h.b=vec("normal");
    require(length2(h.b)>0 && !(c.setup.n(1)==1 && h.b[1]!=0),"invalid halfspace normal");
  } else if (t=="wave") {
    keys(q,{"fluid","type","z0","amplitude","wavelength"},"wave");
    h.type=Shape::Wave; h.z0=q.number("z0"); h.amplitude=q.number("amplitude"); h.wavelength=q.number("wavelength");
    require(h.wavelength>0,"wavelength must be positive");
  } else if (t=="cylinder") {
    keys(q,{"fluid","type","p0","p1","radius"},"cylinder");
    h.type=Shape::Cylinder; h.a=vec("p0"); h.b=vec("p1"); h.radius=q.number("radius");
    require(h.radius>0 && length2(offset(h.a,h.b))>0 && c.setup.n(1)>1,"use a sphere for a disk in a planar case");
  } else throw std::runtime_error("unknown initial shape "+t);
  return h;
}
void output_spec(Case& c,const Json& j,const Json& output) {
  c.interval=output.number("every"); require(c.interval>0,"output.every must be positive");
  c.history_every=pos_int(number(output,"history_every",1));
  if (output.has("probes")) {
    require(output.at("probes").type==Json::Array,"probes must be a list of [x,y,z] points");
    for(auto& q:output.at("probes").arr) {
      Probe p; p.xyz=vector3(q,"probe");
      for(int d=0;d<3;++d) {
        const auto& l=c.setup.lines[d];
        require(p.xyz[d]>=l.front() && p.xyz[d]<=l.back(),"probe outside grid");
        p.ijk[d]=std::min(int(std::upper_bound(l.begin(),l.end(),p.xyz[d])-l.begin())-1,c.setup.n(d)-1);
      }
      require(c.setup.flags[c.setup.index(p.ijk[0],p.ijk[1],p.ijk[2])]==0,"probe inside a solid");
      c.probes.push_back(p);
    }
  }
  if (j.has("reference")) {
    require(j.at("reference").type==Json::Array,"reference must be a list");
    for(auto& q:j.at("reference").arr) require(q.type==Json::String,"expected reference path");
  }
}
Case read_case(const fs::path& input,const fs::path& grid,const fs::path& db) {
  Case c;
  c.source=read_text(input.string());
  const Json j=JsonParser(c.source).parse();
  keys(j,{"name","mode","axisymmetric","grid","fluids","T","p_abs","overrides","gravity","sigma","initial","boundaries",
          "t_end","dt_max","cfl","output","reference","transport_only","vortex_period","max_steps","tolerance","capillary_factor"},"case");
  c.name=j.text("name"); identifier(c.name);
  require(j.text("mode")=="lowspeed","expected mode lowspeed");
  c.geometry=j.text("grid"); identifier(c.geometry);
  c.setup.axisymmetric=boolean(j,"axisymmetric");
  c.temperature=j.number("T"); c.p_abs=number(j,"p_abs",101325);
  require(c.temperature>0 && c.p_abs>0, "T and p_abs must be positive in K and Pa");
  c.setup.gravity=vector3(j.at("gravity"),"gravity");
  c.t_end=j.number("t_end"); c.dt_cap=number(j,"dt_max",c.t_end);
  c.cfl=number(j,"cfl",.35); c.sigma_factor=number(j,"capillary_factor",.5);
  c.max_steps=pos_int(number(j,"max_steps",1e6));
  c.setup.tolerance=number(j,"tolerance",0);
  require(c.t_end>0 && c.dt_cap>0 && c.cfl>0 && c.cfl<=.5 && c.sigma_factor>0 && c.sigma_factor<=1,
          "check t_end, dt_max, cfl (0,0.5] and capillary_factor (0,1]");
  require(c.setup.tolerance>=0 && c.setup.tolerance<1,"invalid relative tolerance");
  c.transport=boolean(j,"transport_only"); c.period=number(j,"vortex_period",0);
  require(c.period>=0 && (c.period==0 || c.transport),"vortex_period requires prescribed transport");
  properties(c,j,db);
  const auto& ini=j.at("initial");
  keys(ini,{"background","shapes","velocity","pressure"},"initial");
  c.background=c.fluid(ini.text("background"))==0;
  c.velocity=vector3(ini.at("velocity"),"initial.velocity");
  c.pressure=ini.number("pressure");
  Json empty; empty.type=Json::Object;
  read_grid(c,grid,j.has("boundaries")?j.at("boundaries"):empty);
  if (c.setup.n(1)==1) require(c.velocity[1]==0 && c.setup.gravity[1]==0,"2-D cases lie in the x-z plane");
  if (c.period>0) {
    require(!c.setup.axisymmetric,"vortex reversal requires Cartesian coordinates");
    for (int d=0;d<3;d++) if (d!=1 || c.setup.n(1)>1)
      require(c.setup.lines[d].front()==0 && close(c.setup.lines[d].back(),1),
              "vortex reversal requires a unit square or cube");
  }
  require(ini.at("shapes").type==Json::Array,"initial.shapes must be an array");
  for (auto& q:ini.at("shapes").arr) c.shapes.push_back(shape(c,q));
  const auto& output=j.at("output");
  keys(output,{"every","probes","history_every"},"output");
  output_spec(c,j,output);
  return c;
}
} // namespace solar
