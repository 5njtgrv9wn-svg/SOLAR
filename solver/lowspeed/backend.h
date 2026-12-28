#pragma once
#include "../base/device.h"
namespace solar {
std::unique_ptr<Device<double>> cpu_double();
std::unique_ptr<Device<float>> device_float(bool gpu);
}
