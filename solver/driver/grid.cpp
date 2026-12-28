// Read aligned PLOT3D blocks and validate every point, patch and join before
// assembling a shared MAC grid. There is only one face at a block interface.
#include "input.h"
#include <bit>
#include <cstdint>
#include <fstream>
#include <limits>
#include <sstream>

namespace solar {
namespace {
static_assert(std::endian::native==std::endian::little && sizeof(double)==8);
struct Brick {
  Index n{}, start{};                         // node counts and global offsets
  VectorField x;
  size_t count=1;
};
struct Face {
  int axis, high;
  Index begin{},end{};                        // adjacent fluid cell, half-open box
};
std::vector<Brick> load_nodes(const fs::path& path,Case& c) {
  std::ifstream f(path,std::ios::binary);
  auto read=[&](void* p, size_t n) {
    if (!f.read(static_cast<char*>(p),std::streamsize(n))) throw std::runtime_error("short PLOT3D file");
  };
  const auto length=fs::file_size(path);
  int32_t nb; read(&nb,4);
  require(nb>=1 && nb<=100000 && 4+12ULL*nb<length,"bad PLOT3D block count");
  c.blocks=nb;
  std::vector<Brick> blocks(nb);
  uint64_t expected=4+12ULL*nb;
  for(auto& b:blocks) {
    for(int d=0;d<3;++d) {
      int32_t n; read(&n,4);
      require(n>=2 && n<=10000000 && b.count<=length/24/n,"invalid block dimensions");
      b.n[d]=n; b.count*=size_t(n);
    }
    require(b.count<=40000000 && b.count<=(length-expected)/24,"PLOT3D size or dimension error");
    expected+=24*b.count;
  }
  require(expected==length,"PLOT3D byte count disagrees with header");
  auto& s=c.setup;
  for(auto& b:blocks) {
    Field tmp(b.count);
    for(int d=0,step=1;d<3;step*=b.n[d++]) {
      read(tmp.data(),8*tmp.size());
      for(int i=0;i<b.n[d];++i) {
        double x=tmp[size_t(i)*step];
        require(std::isfinite(x) && (i==0 || x>b.x[d].back()),"grid axes must increase strictly");
        b.x[d].push_back(x);
        s.lines[d].push_back(x);
      }
      for(size_t j=0;j<tmp.size();++j)
        if (tmp[j]!=b.x[d][(j/step)%b.n[d]]) throw std::runtime_error("expected orthogonal common grid lines");
    }
  }
  c.hmin=std::numeric_limits<double>::infinity();
  size_t padded=1;
  for(int d=0;d<3;++d) {
    auto& l=s.lines[d];
    std::sort(l.begin(),l.end());
    l.erase(std::unique(l.begin(),l.end()),l.end());
    require(l.size()+5<=40000000/padded,"assembled box exceeds 40M padded cells");
    padded*=l.size()+5;
    for(auto& b:blocks) {
      b.start[d]=int(std::lower_bound(l.begin(),l.end(),b.x[d].front())-l.begin());
      require(b.start[d]+b.x[d].size()<=l.size() && std::equal(b.x[d].begin(),b.x[d].end(),l.begin()+b.start[d]),
              "blocks must share a single set of grid lines");
    }
    if (d==1 && s.n(1)==1) continue;
    for(int i=0;i<s.n(d);++i) {
      double h=width(s,d,i);
      c.hmin=std::min(c.hmin,h); c.hmax=std::max(c.hmax,h);
    }
  }
  require(s.n(1)>1 || close(width(s,1,0),c.hmin),"planar y thickness must equal minimum spacing");
  s.flags.assign(s.size(),-1);
  for(const auto& b:blocks)
    for(int k=0;k<b.n[2]-1;++k) for(int j=0;j<b.n[1]-1;++j) for(int i=0;i<b.n[0]-1;++i) {
      auto& flag=s.flags[s.index(i+b.start[0],j+b.start[1],k+b.start[2])];
      if (flag!=-1) throw std::runtime_error("overlapping blocks");
      flag=0; ++c.count;
    }
  return blocks;
}
Face read_face(std::istringstream& row,const std::vector<Brick>& blocks) {
  int block,face,lo[2],hi[2];
  require(bool(row>>block>>face>>lo[0]>>hi[0]>>lo[1]>>hi[1]),"malformed map line");
  require(block>=1 && block<=int(blocks.size()) && face>=1 && face<=6,"invalid block or face");
  const auto& b=blocks[block-1];
  int d=((face-1)/2+2)%3, high=(face%2==0);
  Face f{d,high,b.start,b.start};
  f.begin[d]+=high ? b.n[d]-2 : 0; f.end[d]=f.begin[d]+1;
  for(int r=0;r<2;++r) {
    int e=(d+r+1)%3;
    require(lo[r]>=1 && lo[r]<hi[r] && hi[r]<=b.n[e],"bad or reversed patch range on aligned grid");
    f.begin[e]+=lo[r]-1; f.end[e]+=hi[r]-1;
  }
  return f;
}
template<class F> void visit(const Face& a,F f) {
  for(int k=a.begin[2];k<a.end[2];++k) for(int j=a.begin[1];j<a.end[1];++j)
    for(int i=a.begin[0];i<a.end[0];++i) f(Index{i,j,k});
}
int boundary(Case& c,const Json& bc,const std::string& name,const std::string& type,int d,int side,bool exterior) {
  auto& s=c.setup;
  int ty=0;
  if(type=="WALL") ty=wall;
  else if(type=="SLIP_WALL" || type=="SYMMETRY" || type=="Symmetry-Y" || type=="AXIS") ty=slip;
  else if(type=="INFLOW") ty=inlet;
  else if(type=="OPEN") ty=atmosphere;
  else if(type=="OUTFLOW") ty=outlet;
  require(ty>0,"unknown boundary "+type);
  require((type=="Symmetry-Y")== (s.n(1)==1 && d==1),"Symmetry-Y required on planar sides only");
  require((type=="AXIS")== (exterior && s.axisymmetric && d==0 && !side && s.lines[0].front()==0),"use AXIS at r=0 in axisymmetric cases only");
  if (ty>=atmosphere) c.closed=false;
  Json empty; empty.type=Json::Object;
  auto& p=bc.has(name)?bc.at(name):empty;
  if (ty==wall) keys(p,{"velocity","contact_angle_deg"},name);
  if (ty==slip) keys(p,{},name);
  if (ty==inlet) {keys(p,{"velocity","fluid"},name); require(p.has("velocity")&&p.has("fluid"),name+": specify inflow velocity and fluid");}
  if (ty==atmosphere) keys(p,{"fluid","pressure"},name);
  if (ty==outlet) keys(p,{"pressure"},name);
  const Vec3 v=p.has("velocity") ? vector3(p.at("velocity"),name+".velocity") : Vec3{};
  if (s.n(1)==1) require(v[1]==0,"2-D boundary with nonzero y velocity");
  if (ty==wall) require(v[d]==0,"wall velocity must be tangential");
  if (ty==inlet) require((side?-1:1)*v[d]>0,"inflow velocity must point into domain");
  const double angle=number(p,"contact_angle_deg",90);
  require(angle>0 && angle<180,"contact angle must lie between 0 and 180 degrees");
  const double first=p.has("fluid")?c.fluid(p.text("fluid"))==0:c.background;
  const int id=int(s.patches.size()/8);
  s.patches.insert(s.patches.end(),{v[0], v[1], v[2],first,number(p,"pressure",0),
                    angle==90 ? 0. : std::cos(angle*pi/180.),0.,0.});
  return 16*id+ty;
}
bool same_patch(int a,int b,const Field& p) {
  return a<0 || ((a&15)==(b&15) && std::equal(p.begin()+8*(a>>4),p.begin()+8*(a>>4)+8,p.begin()+8*(b>>4)));
}
} // namespace
void read_grid(Case& c,const fs::path& path,const Json& bc) {
  Setup& s=c.setup;
  require(bc.type==Json::Object,"boundaries must be an object");
  const auto summary=read_json((path/"grid.json").string());
  require(summary.text("geometry")==c.geometry,"case and mesh geometry differ");
  c.kind=summary.text("kind"); c.level=summary.text("level");
  require(c.kind=="uniform" || c.kind=="stretched","only uniform or stretched orthogonal blocks are supported");
  const auto blocks=load_nodes(path/"grid.x",c);
  require(summary.number("cells_total")==double(c.count) && summary.number("dimensions")==(s.n(1)==1?2:3),
          "grid.json cell or dimension mismatch");
  require(close(c.hmin,summary.number("h_min")) && close(c.hmax,summary.number("h_max")) &&
          (c.kind!="uniform" || close(c.hmin,c.hmax)),"grid spacing differs from metadata");
  require(!s.axisymmetric || (s.n(1)==1 && s.lines[0].front()>=0),"axisymmetric cases require an x-z plane with x >= 0");
  const auto& per=summary.at("cells_per_block");
  require(per.type==Json::Array && per.arr.size()==blocks.size(),"invalid cells_per_block");
  for(size_t b=0;b<blocks.size();++b) {
    const Index& n=blocks[b].n;
    require(per.arr[b].type==Json::Number && per.arr[b].num==double(n[0]-1)*(n[1]-1)*(n[2]-1),"block count mismatch");
  }
  const auto& names=summary.at("names");
  require(names.type==Json::Array,"expected boundary names");
  size_t named=0;
  std::set<std::string> known;
  s.patches.assign(8,0.);
  std::vector<unsigned char> covered(s.size());
  Index periodic_faces{}, outer_faces{};
  auto mark=[&](const Face& a,Index q) {
    auto k=s.index(q[0],q[1],q[2]);
    int bit=1<<(2*a.axis+a.high);
    if(s.flags[k] || (covered[k]&bit)) throw std::runtime_error("duplicate map face");
    covered[k]|=bit;
    q[a.axis]+=a.high?1:-1;
    return s.index(q[0],q[1],q[2]);
  };
  std::ifstream input(path/"grid.nmf");
  require(bool(input),"cannot open grid.nmf");
  int header=-1;
  bool have_pressure=false;
  double inflow=0;
  for(std::string line;std::getline(input,line);) {
    std::istringstream row(line.substr(0,line.find('#')));
    if((row>>std::ws).eof()) continue;
    if(header==-1) {
      int nb; require(bool(row>>nb) && nb==c.blocks,"wrong block count in grid.nmf"); ++header;
    } else if(header<c.blocks) {
      int n; Index dims;
      require(bool(row>>n>>dims[0]>>dims[1]>>dims[2]) && n==header+1 && dims==blocks[header].n,"wrong block dimensions in grid.nmf");
      ++header;
    } else {
      std::string type; row>>type;
      Face a=read_face(row,blocks);
      int d=a.axis;
      auto exterior=[&](const Face& r){return r.begin[d]==(r.high?s.n(d)-1:0);};
      if(type=="PERIODIC" || type=="ONE_TO_ONE") {
        Face b=read_face(row,blocks);
        std::string swap;
        require(bool(row>>swap) && swap=="FALSE" && d==b.axis && a.high!=b.high,"unaligned block join");
        for(int e=0;e<3;++e) if(e!=d)
          require(a.begin[e]==b.begin[e] && a.end[e]==b.end[e],"mismatched transverse join extents");
        bool periodic=type=="PERIODIC";
        if(periodic) {
          require(exterior(a) && exterior(b) && !(d==1 && s.n(1)==1) && !(s.axisymmetric && d==0),
                  "periodic pair must span a valid outer dimension");
          s.periodic[d]=true; ++periodic_faces[d];
        } else require(a.begin[d]+(a.high?1:-1)==b.begin[d],"disconnected join");
        visit(a,[&](Index q) {
          auto m=mark(a,q); q[d]=b.begin[d]; auto n=mark(b,q);
          if(periodic) s.flags[m]=s.flags[n]=copy_flag;
        });
      } else {
        require(named<names.arr.size() && names.arr[named].type==Json::String,"missing boundary name");
        const auto& name=names.arr[named++].str;
        require(!name.empty(),"empty boundary name"); known.insert(name);
        int code=boundary(c,bc,name,type,d,a.high,exterior(a)), ty=code&15;
        if(exterior(a)) ++outer_faces[d];
        else require(ty==wall || ty==slip,"pressure and inflow boundaries must be exterior");
        if(ty==inlet) inflow+=std::abs(s.patches[8*(code>>4)+d]);
        if(ty==atmosphere || ty==outlet) have_pressure=true;
        visit(a,[&](Index q) {
          int& f=s.flags[mark(a,q)];
          if(f==0) throw std::runtime_error("physical condition on an internal join");
          if(!same_patch(f,code,s.patches)) throw std::runtime_error("conflicting boundary properties at a solid cell");
          f=code;
        });
      }
    }
    require((row>>std::ws).eof(),"trailing columns in grid.nmf");
  }
  require(header==c.blocks && named==names.arr.size(),"incomplete map or stale grid.json");
  require(inflow==0 || have_pressure,"inflow needs a pressure exit");
  for(auto& [name,obj]:bc.obj) require(known.count(name),"unknown boundary name "+name);
  for(int d=0;d<3;++d) require(!periodic_faces[d] || !outer_faces[d],"periodicity must cover the whole axis");
  for(auto& b:blocks)
    for(int k=0;k<b.n[2]-1;++k) for(int j=0;j<b.n[1]-1;++j) for(int i=0;i<b.n[0]-1;++i) {
      Index local{i,j,k};
      auto mask=covered[s.index(i+b.start[0],j+b.start[1],k+b.start[2])];
      for(int d=0;d<3;++d) for(int hi=0;hi<2;++hi)
        if ((local[d]==(hi?b.n[d]-2:0)) != bool(mask&(1<<(2*d+hi))))
          throw std::runtime_error("uncovered block face");
    }
  // Extend physical flags across the remaining halo layers, preferring a
  // physical wall at the intersection of periodic and nonperiodic directions.
  for(int k=-3;k<s.n(2)+3;++k) for(int j=-3;j<s.n(1)+3;++j) for(int i=-3;i<s.n(0)+3;++i) {
    int& f=s.flags[s.index(i,j,k)]; if (f>=0) continue;
    Index q{i,j,k},r=q;
    for(int d=0;d<3;++d)
      r[d]=s.periodic[d] ? (q[d]%s.n(d)+s.n(d))%s.n(d) : std::clamp(q[d],0,s.n(d)-1);
    for(int d=0;d<3;++d) if(!s.periodic[d] && (q[d]<0 || q[d]>=s.n(d))) {
      Index w=r; w[d]=q[d]<0?-1:s.n(d);
      int other=s.flags[s.index(w[0],w[1],w[2])];
      if(other>0) {f=other;break;}
    }
    if (f<0) f=(r!=q && s.flags[s.index(r[0],r[1],r[2])]==0)?copy_flag:wall;
  }
}
} // namespace solar
