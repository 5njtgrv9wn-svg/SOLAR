#include "output.h"
#include <bit>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>

namespace solar {
constexpr double missing=std::numeric_limits<double>::quiet_NaN();
std::string quote(std::string_view s) {
  std::ostringstream out; out << '"';
  for(unsigned char c:s) {
    if(c=='\\' || c=='"') out << '\\' << c;
    else if(c<32) out << "\\u" << std::hex << std::setw(4) << std::setfill('0') << int(c);
    else out << c;
  }
  out << '"'; return out.str();
}
std::ofstream stream(const fs::path& p) {
  std::ofstream f;
  f.exceptions(std::ios::failbit|std::ios::badbit);
  f.open(p,std::ios::binary);
  f << std::setprecision(17);
  return f;
}
namespace {
Vec3 velocity(const State& q,size_t n,const Index& st) {
  Vec3 u;
  for(int d=0;d<3;++d) u[d]=(q.u[d][n]+q.u[d][n+st[d]])*.5;
  return u;
}
// Perimeter of a closed interior planar interface. The filter is used only for
// locating contour crossings. It has no effect on the solver or area integral.
double perimeter(const Setup& s,const Field& f) {
  int nx=s.n(0), nz=s.n(2);
  if(s.n(1)>1 || s.axisymmetric || nx<3 || nz<3) return missing;
  const auto st=strides(s);
  Field a(nx*nz);
  bool any=false;
  for(int k=0;k<nz;++k) for(int i=0;i<nx;++i) {
    auto n=s.index(i,0,k);
    if(s.flags[n]) continue;
    if(f[n]>0 && (i==0 || k==0 || i==nx-1 || k==nz-1)) return missing;
    double v=0;
    for(int r=-1;r<=1;++r) for(int l=-1;l<=1;++l) {
      auto j=n+r*st[2]+l;
      if(s.flags[j]==0) v+=f[j]*(r==0 ? 2 : 1)*(l==0 ? 2 : 1);
      else if(f[n]>=.5) return missing;
    }
    a[i+k*nx]=v/16;
    any|=v>=8;
  }
  if(!any) return missing;
  double p=0;
  for(int k=0;k<nz-1;++k) for(int i=0;i<nx-1;++i) {
    int n=i+k*nx;
    double b[4]={a[n],a[n+1],a[n+1+nx],a[n+nx]};
    if((b[0]>=.5)==(b[1]>=.5) && (b[1]>=.5)==(b[2]>=.5) && (b[2]>=.5)==(b[3]>=.5)) continue;
    double dx=centre(s,0,i+1)-centre(s,0,i),dz=centre(s,2,k+1)-centre(s,2,k);
    double x[4]={0,dx,dx,0},z[4]={0,0,dz,dz},px[4],pz[4];
    int count=0;
    for(int r=0;r<4;++r) {
      int l=(r+1)%4;
      if((b[r]>=.5)==(b[l]>=.5)) continue;
      double t=(.5-b[r])/(b[l]-b[r]);
      px[count]=std::lerp(x[r],x[l],t); pz[count]=std::lerp(z[r],z[l],t); ++count;
    }
    auto segment=[&](int l,int r){return std::hypot(px[l]-px[r],pz[l]-pz[r]);};
    if(count==2) p+=segment(0,1);
    else if(count==4) {
      bool same=((b[0]-.5)*(b[2]-.5)>=(b[1]-.5)*(b[3]-.5));
      p+=same ? segment(0,1)+segment(2,3) : segment(3,0)+segment(1,2);
    }
  }
  return p>0 ? p : missing;
}
} // namespace

Measures measure(const Case& c,const State& q) {
  const auto& s=c.setup;
  const Index st=strides(s);
  Measures m;
  double w1=0,w2=0;
  m.front=missing;
  cells(s,[&](int i,int j,int k,size_t n) {
    double a=q.c[n],v=volume(s,i,j,k),x=a*v,y=(1-a)*v;
    auto u=velocity(q,n,st);
    double speed2=length2(u);
    if(!std::isfinite(speed2) || !std::isfinite(q.p[n]) || !std::isfinite(a))
      throw std::runtime_error("non-finite solution at sample");
    m.lo=std::min(m.lo,a); m.hi=std::max(m.hi,a);
    m.v1+=x; m.v2+=y;
    m.energy+=.5*speed2*(s.rho[0]*x+s.rho[1]*y);
    m.speed=std::max(m.speed,speed2);
    m.z+=x*centre(s,2,k); m.rise+=x*u[2];
    if(a>.99) {m.p1+=q.p[n]*v; w1+=v;}
    if(a<.01) {m.p2+=q.p[n]*v; w2+=v;}
    if(a>=.5) {
      double r=s.lines[0][i+1];
      if(i+1<s.n(0) && !s.flags[n+1] && q.c[n+1]<.5)
        r=std::lerp(centre(s,0,i),centre(s,0,i+1),(a-.5)/(a-q.c[n+1]));
      if(!std::isfinite(m.front) || m.front<r) m.front=r;
    }
  });
  m.speed=std::sqrt(m.speed);
  m.p1=w1>0 ? m.p1/w1 : missing;
  m.p2=w2>0 ? m.p2/w2 : missing;
  m.z=m.v1>0 ? m.z/m.v1 : missing;
  m.rise=m.v1>0 ? m.rise/m.v1 : missing;
  m.circularity=m.v1>0 && m.v2>0 ? 2*std::sqrt(pi*m.v1/width(s,1,0))/perimeter(s,q.c) : missing;
  return m;
}

void describe(std::ostream& f,const Case& c) {
  auto& s=c.setup;
  const bool shear_enabled=!c.transport && (!s.shear[0].log_mu.empty() || !s.shear[1].log_mu.empty());
  f << std::setprecision(17)
    << "  \"name\":" << quote(c.name) << ",\"mode\":\"lowspeed\",\"transport_only\":" << (c.transport?"true":"false")
    << ",\"device\":\"" << (s.gpu?"gpu":"cpu") << "\",\"precision\":\"" << (s.single?"single":"double") << "\",\n"
    << "  \"geometry\":" << quote(c.geometry) << ",\"level\":" << quote(c.level) << ",\"kind\":" << quote(c.kind)
    << ",\"cells\":" << c.count << ",\"blocks\":" << c.blocks << ",\"shape\":[" << s.n(0) << ',' << s.n(1) << ',' << s.n(2) << "],\n"
    << "  \"h_min\":" << c.hmin << ",\"h_max\":" << c.hmax << ",\"closed\":" << (c.closed?"true":"false")
    << ",\"axisymmetric\":" << (s.axisymmetric?"true":"false") << ",\"T\":" << c.temperature << ",\"p_abs\":" << c.p_abs
    << ",\"sigma\":" << s.sigma << ",\"shear_rate_enabled\":" << (shear_enabled?"true":"false");
  const bool startup=!c.transport && s.project_at_start();
  f << ",\"startup_projection\":" << (startup?"true":"false")
    << ",\"capillary_startup_projection\":" << (startup && s.sigma>0?"true":"false");
  if (s.n(1)>1) f << ",\"sweep_order\":\"xyz,zyx,yzx,xzy,zxy,yxz\"";
  f << ",\"fluids\":[\n";
  for(int i=0;i<2;++i) {
    f << "    {\"id\":" << quote(c.fluids[i]) << ",\"rho\":" << s.rho[i] << ",\"mu\":" << s.mu[i]
      << ",\"mu_model\":" << quote(c.mu_model[i]) << ",\"table_relative_error\":" << c.table_error[i];
    const auto& law=s.shear[i];
    if (!law.log_mu.empty()) {
      f << ",\"shear_table\":{\"log_g0\":" << law.log_g0 << ",\"inv_dlog_g\":" << law.inv_dlog_g
        << ",\"log_mu\":[";
      for (size_t k=0;k<law.log_mu.size();++k) f << (k?",":"") << law.log_mu[k];
      f << "]}";
    }
    f << "}" << (i==0?",\n":"\n");
  }
  f << "  ],\"warnings\":[";
  for(size_t i=0;i<c.warnings.size();++i) f << (i?",":"") << quote(c.warnings[i]);
  f << "]";
}
Run::Run(const Case& input,const fs::path& path):c(input),out(path) {
  prepare_directory(c,out);
  history=stream(out/"history.csv"); probes=stream(out/"probes.csv");
  history << "step,time,dt,volume1,volume2,inflow1,balance1,kinetic_energy,max_speed,pressure_residual,pressure_iterations,"
             "viscous_residual,viscous_iterations,max_divergence,max_shear,alpha_min,alpha_max,centroid_z,rise_speed,"
             "circularity,front_x,pressure1,pressure2,first_pressure_residual,pressure_refined\n";
  probes << "step,time,probe,x,y,z,alpha1,u,v,w,p\n";
}
void prepare_directory(const Case& c,const fs::path& out) {
  require(!fs::exists(out) || (fs::is_directory(out) && fs::is_empty(out)),"output directory must be new or empty");
  fs::create_directories(out);
  auto src=stream(out/"case.json"); src << c.source; src.close();
  auto grid=stream(out/"axes.json");
  grid << "{\n";
  for(int d=0;d<3;++d) {
    grid << "  \"" << "xyz"[d] << "\":[";
    for(int i=0;i<=c.setup.n(d);++i) grid << (i?",":"") << c.setup.lines[d][i];
    grid << (d==2?"]\n": "],\n");
  }
  grid << "}\n"; grid.close();
}
double Run::seconds() const {return elapsed+std::chrono::duration<double>(Clock::now()-start).count();}
void Run::record(const Stats& st) {
  stats=st;
  auto& s=c.setup;
  double tol=s.tolerance>0?s.tolerance:(s.single?2.e-5:1.e-9);
  pressure_misses+=st.pressure_residual>tol;
  pressure_refinements+=st.pressure_refined;
  peak_first_pressure=std::max(peak_first_pressure,st.first_pressure_residual);
  viscous_misses+=st.viscous_residual>tol;
  peak_div=std::max(peak_div,st.max_divergence); peak_pr=std::max(peak_pr,st.pressure_residual);
  peak_vr=std::max(peak_vr,st.viscous_residual); peak_shear=std::max(peak_shear,st.max_shear);
  min_c=std::min(min_c,st.c_min); max_c=std::max(max_c,st.c_max);
  flux+=st.net_volume_in;
}
void Run::observe(const State& q) {
  auto& s=c.setup;
  const auto m=values=measure(c,q);
  if(step==0) initial=m.v1;
  min_c=std::min(min_c,m.lo); max_c=std::max(max_c,m.hi);
  balance=m.v1-initial-flux;
  max_balance=std::max(max_balance,std::abs(balance));
  history << step << ',' << time << ',' << dt << ',' << m.v1 << ',' << m.v2 << ',' << flux << ',' << balance << ','
          << m.energy << ',' << m.speed << ',' << stats.pressure_residual << ',' << stats.pressure_iterations << ','
          << stats.viscous_residual << ',' << stats.viscous_iterations << ',' << stats.max_divergence << ',' << stats.max_shear
          << ',' << m.lo << ',' << m.hi;
  for(auto x:{m.z,m.rise,m.circularity,m.front,m.p1,m.p2}) {
    history << ','; if(std::isfinite(x)) history << x;
  }
  history << ',' << stats.first_pressure_residual << ',' << int(stats.pressure_refined) << '\n';
  for(size_t h=0;h<c.probes.size();++h) {
    auto& p=c.probes[h];
    auto n=s.index(p.ijk[0],p.ijk[1],p.ijk[2]);
    auto v=velocity(q,n,strides(s));
    probes << step << ',' << time << ',' << h << ',' << p.xyz[0] << ',' << p.xyz[1] << ',' << p.xyz[2] << ','
           << q.c[n] << ',' << v[0] << ',' << v[1] << ',' << v[2] << ',' << q.p[n] << '\n';
  }
}
void Run::write_frame(const State& q) {
  const auto& s=c.setup;
  const auto st=strides(s);
  snapshot(c,out,frame,step,time,[&](int d,size_t n) {
    return d==0?q.c[n]:d==1?1-q.c[n]:d<5?(q.u[d-2][n]+q.u[d-2][n+st[d-2]])*.5:d==5?q.p[n]:1.;
  });
  ++frame;
}
void snapshot(const Case& c,const fs::path& out,int frame,int step,double time,const Values& value,bool compressible) {
  const auto& s=c.setup;
  const int count=compressible?11:7;
  std::ostringstream id; id << "fields_" << std::setfill('0') << std::setw(6) << frame;
  auto prefix=out/id.str();
  auto file=stream(prefix.string()+".bin");
  static_assert(sizeof(float)==4 && std::endian::native==std::endian::little);
  std::vector<float> plane(size_t(s.n(0))*s.n(1)*s.n(2));
  for(int d=0;d<count;++d) {
    size_t m=0;
    for(int k=0;k<s.n(2);++k) for(int j=0;j<s.n(1);++j) for(int i=0;i<s.n(0);++i) {
      auto n=s.index(i,j,k);
      float v=0;
      if(s.flags[n]==0) {
        v=float(value(d,n));
        if(!std::isfinite(v)) throw std::runtime_error("cannot represent snapshot as float32");
      }
      plane[m++]=v;
    }
    file.write(reinterpret_cast<const char*>(plane.data()),plane.size()*sizeof(float));
  }
  file.close();
  auto meta=stream(prefix.string()+".json");
  meta << "{\n  \"time\":" << time << ",\"step\":" << step << ",\"file\":" << quote(id.str()+".bin")
       << ",\"axes\":\"axes.json\",\"dtype\":\"<f4\",\n"
       << "  \"layout\":\"variable,k,j,i\",\"shape\":[" << count << "," << s.n(2) << ',' << s.n(1) << ',' << s.n(0) << "],\n"
       << "  \"variables\":[\"alpha1\",\"alpha2\",\"u\",\"v\",\"w\",\"p\",\"active\"" << (compressible?",\"m1\",\"m2\",\"E\",\"rho\"":"") << "],\n"
       << "  \"units\":[\"1\",\"1\",\"m/s\",\"m/s\",\"m/s\",\"Pa\",\"1\"" << (compressible?",\"kg/m3\",\"kg/m3\",\"J/m3\",\"kg/m3\"":"") << "],\"fluids\":["
       << quote(c.fluids[0]) << ',' << quote(c.fluids[1]) << "]\n}\n";
  meta.close();
}
void Run::status(const std::string& state,const std::string& detail) const {
  auto f=stream(out/"status.tmp");
  f << "{\n  \"status\":" << quote(state) << ",\"detail\":" << quote(detail) << ",\n";
  describe(f,c);
  f << ",\n  \"time\":" << time << ",\"steps\":" << step << ",\"frames\":" << frame << ",\"wall_seconds\":" << seconds()
    << ",\n  \"initial_volume1\":" << initial << ",\"net_volume_in1\":" << flux << ",\"balance1\":" << balance
    << ",\"max_abs_balance1\":" << max_balance << ",\"alpha_min\":" << min_c << ",\"alpha_max\":" << max_c
    << ",\n  \"peak_divergence\":" << peak_div << ",\"peak_pressure_residual\":" << peak_pr << ",\"peak_viscous_residual\":" << peak_vr
    << ",\"pressure_refinements\":" << pressure_refinements << ",\"peak_first_pressure_residual\":" << peak_first_pressure
    << ",\"pressure_misses\":" << pressure_misses << ",\"viscous_misses\":" << viscous_misses << ",\"peak_shear\":" << peak_shear << "\n}\n";
  f.close(); fs::rename(out/"status.tmp",out/"status.json");
}
} // namespace solar
