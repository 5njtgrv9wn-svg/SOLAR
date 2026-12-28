#include "checkpoint.h"
#include <bit>
#include <cmath>
#include <iomanip>

namespace solar {
namespace {
constexpr std::uint64_t format=0x0352414c4f53ull;  // SOLAR, version 3
fs::path field_name(int index) {
  std::ostringstream label;
  label<<"fields_"<<std::setfill('0')<<std::setw(6)<<index;
  return label.str();
}
void accumulate(std::uint64_t& sum,const void* ptr,size_t bytes) {
  auto p=static_cast<const unsigned char*>(ptr);
  for (size_t i=0;i<bytes;++i) { sum^=p[i]; sum*=1099511628211ull; }
}
void append_file(std::uint64_t& sum,const fs::path& path,std::uint64_t start,std::uint64_t end) {
  require(end>=start && fs::file_size(path)>=end,"short checkpoint output");
  if (start==end) return;
  std::ifstream file(path,std::ios::binary);
  file.exceptions(std::ios::failbit|std::ios::badbit);
  file.seekg(start);
  std::array<char,65536> buffer;
  while (start<end) {
    auto n=std::min<std::uint64_t>(end-start,buffer.size());
    file.read(buffer.data(),n);
    accumulate(sum,buffer.data(),n);
    start+=n;
  }
}
} // namespace

// FNV-1a checks for accidental changes to inputs or payload. Use trusted
// run folders. This is not an authentication mechanism.
void Checkpoint::mix(const void* ptr,size_t bytes) {
  accumulate(digest,ptr,bytes);
}
void Checkpoint::transfer(void* ptr,size_t bytes) {
  if (!bytes) return;
  auto data=static_cast<char*>(ptr);
  if (loading) f.read(data,bytes);
  else f.write(data,bytes);
  mix(ptr,bytes);
}
Checkpoint::Checkpoint(const Case& c,const fs::path& out,const fs::path& from,const std::string& settings)
 : source(from),destination(out),loading(!from.empty()) {
  static_assert(std::endian::native==std::endian::little && sizeof(double)==8 && sizeof(int)==4);
  f.exceptions(std::ios::badbit|std::ios::failbit);
  if (loading) {
    require(fs::is_regular_file(source/"checkpoint.bin"),"checkpoint.bin missing in restart directory");
    f.open(source/"checkpoint.bin",std::ios::binary|std::ios::in);
  } else f.open(destination/"checkpoint.tmp",std::ios::binary|std::ios::out|std::ios::trunc);
  std::uint64_t version=format;
  value(version);
  require(version==format,"unsupported checkpoint format");
  auto input=[&](const auto& array) {
    std::uint64_t n=array.size();
    mix(&n,sizeof n);
    if (n) mix(array.data(),n*sizeof(array[0]));
  };
  input(c.source); input(settings);
  const auto& s=c.setup;
  for (auto& axis:s.lines) input(axis);
  input(s.periodic); input(s.flags); input(s.patches);
  for (auto& law:s.shear) {
    input(law.log_mu);
    mix(&law.log_g0,sizeof law.log_g0); mix(&law.inv_dlog_g,sizeof law.inv_dlog_g);
  }
  std::uint64_t expected=digest, saved=digest;
  value(saved);
  require(saved==expected,"checkpoint differs in case, grid, properties, precision or device");
}
void Checkpoint::log(const char* name,std::ofstream& stream) {
  stream.flush();
  logs.push_back({name,&stream,static_cast<std::uint64_t>(stream.tellp())});
  value(logs.back().bytes);
}
void Checkpoint::copy_outputs(const Case& c,int count,int step,double time,int variables) {
  require(count>=1 && step>=0 && step<=c.max_steps && count<=step+1,"invalid checkpoint counters");
  require(time>=0 && time<c.t_end,"checkpoint has reached t_end or has invalid time");
  require(std::abs(time-(count-1)*c.interval)<=1.e-12*c.t_end,"checkpoint time is off the output schedule");
  require(read_text((source/"case.json").string())==c.source,"archived case differs from checkpoint");
  require(read_text((source/"axes.json").string())==read_text((destination/"axes.json").string()),
          "archived coordinates differ from checkpoint");
  for (auto& log:logs) {
    auto path=source/log.name;
    require(log.bytes>=static_cast<std::uint64_t>(log.stream->tellp()) && fs::file_size(path)>=log.bytes,
            "incomplete checkpoint history");
    std::ifstream old(path,std::ios::binary);
    old.exceptions(std::ios::failbit|std::ios::badbit);
    log.stream->seekp(0);
    std::array<char,65536> buffer;
    for (auto left=log.bytes;left;) {
      size_t n=std::min<std::uint64_t>(left,buffer.size());
      old.read(buffer.data(),n);
      log.stream->write(buffer.data(),n);
      left-=n;
    }
  }
  size_t bytes=size_t(variables)*sizeof(float)*c.setup.n(0)*c.setup.n(1)*c.setup.n(2);
  for (int i=0;i<count;++i) {
    fs::path m=field_name(i), b=m;
    m.replace_extension(".json"); b.replace_extension(".bin");
    Json j=read_json((source/m).string());
    require(j.text("file")==b.string() && fs::file_size(source/b)==bytes &&
            std::abs(j.number("time")-i*c.interval)<=1.e-12*c.t_end &&
            (i+1<count || j.number("step")==step), "incomplete or inconsistent checkpoint snapshots");
    fs::copy_file(source/m,destination/m);
    fs::copy_file(source/b,destination/b);
  }
}
void Checkpoint::update(OutputChecks& sums,int count) const {
  require(logs.size()<=sums.positions.size(),"too many checkpoint logs");
  for (size_t i=0;i<logs.size();++i) {
    const auto& log=logs[i];
    log.stream->flush();
    append_file(sums.sums[i],destination/log.name,sums.positions[i],log.bytes);
    sums.positions[i]=log.bytes;
  }
  for (;sums.frames<count;++sums.frames) {
    for (auto ext:{".json",".bin"}) {
      auto path=destination/field_name(sums.frames).replace_extension(ext);
      auto bytes=fs::file_size(path);
      accumulate(sums.sums.back(),&bytes,sizeof bytes);
      append_file(sums.sums.back(),path,0,bytes);
    }
  }
}
void Checkpoint::finish(const Case& c,int count,int step,double time,int variables,OutputChecks& archive) {
  if (!loading) update(archive,count);
  auto sums=archive.sums;
  for (auto& sum:sums) value(sum);
  std::uint64_t saved=digest;
  if (loading) {
    f.read(reinterpret_cast<char*>(&saved),sizeof saved);
    auto bytes=f.tellg();
    f.close();
    require(saved==digest && std::uintmax_t(bytes)==fs::file_size(source/"checkpoint.bin"),
            "corrupt checkpoint or wrong size");
    copy_outputs(c,count,step,time,variables);
    update(archive,count);
    require(archive.sums==sums,"archived checkpoint outputs have changed");
  } else {
    f.write(reinterpret_cast<const char*>(&saved),sizeof saved);
    f.close();
    fs::rename(destination/"checkpoint.tmp",destination/"checkpoint.bin");
  }
}
} // namespace solar
