// Kernel names are shared across both host precisions and Metal.
#include "../base/device.h"
#include "../base/kernel.h"
#include "backend.h"

namespace solar {
namespace fp32 {
using real = float;
using Args = ArgsOf<real>;
using namespace std;
#include "kernels.h"
static CpuTable<real> kernels() {
  CpuTable<real> t;
#include "kernels.reg"
  return t;
}
}
namespace fp64 {
using real = double;
using Args = ArgsOf<real>;
using namespace std;
#include "kernels.h"
static CpuTable<real> kernels() {
  CpuTable<real> t;
#include "kernels.reg"
  return t;
}
}
std::unique_ptr<Device<double>> cpu_double() { return std::make_unique<CpuDevice<double>>(fp64::kernels()); }
std::unique_ptr<Device<float>> device_float(bool gpu) {
  if (!gpu) return std::make_unique<CpuDevice<float>>(fp32::kernels());
#ifdef __APPLE__
  static constexpr char source[] =
#include "flow_metal.inc"
  ;
  return std::make_unique<GpuDevice>(source);
#else
  throw std::runtime_error("Metal requires an Apple GPU");
#endif
}
}
