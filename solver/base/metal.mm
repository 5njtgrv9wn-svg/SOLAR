#include "metal.h"
#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#include <cstring>
#include <map>
#include <stdexcept>
#include <vector>

struct Gpu::Impl {
  id<MTLDevice> dev; id<MTLCommandQueue> queue; id<MTLLibrary> lib;
  std::map<std::string, id<MTLComputePipelineState>> pso;
  std::vector<id<MTLBuffer>> buffers;
  id<MTLCommandBuffer> cb = nil, last = nil; id<MTLComputeCommandEncoder> enc = nil;
  double gpu = 0; int count = 0;
};
Gpu::Gpu(const char* source) : p(new Impl) {
  @autoreleasepool {
    p->dev = MTLCreateSystemDefaultDevice();
    if (!p->dev) throw std::runtime_error("no Metal device");
    p->queue = [p->dev newCommandQueue];
    MTLCompileOptions* o = [MTLCompileOptions new];
    o.mathMode = MTLMathModeSafe;
    NSError* e = nil;
    p->lib = [p->dev newLibraryWithSource:@(source) options:o error:&e];
    if (!p->lib) throw std::runtime_error(std::string("Metal source: ") + e.localizedDescription.UTF8String);
    for (NSString* n in p->lib.functionNames) {
      id<MTLComputePipelineState> q = [p->dev newComputePipelineStateWithFunction:[p->lib newFunctionWithName:n] error:&e];
      if (!q) throw std::runtime_error(std::string(n.UTF8String) + ": " + e.localizedDescription.UTF8String);
      p->pso[n.UTF8String] = q;
    }
  }
}
Gpu::~Gpu() { if (p->enc) [p->enc endEncoding]; }
Gpu::Buffer Gpu::make(size_t bytes) {
  @autoreleasepool {
    bytes = bytes < 16 ? 16 : bytes;
    id<MTLBuffer> b = [p->dev newBufferWithLength:bytes options:MTLResourceStorageModeShared];
    if (!b) throw std::runtime_error("not enough memory for a GPU buffer");
    memset(b.contents, 0, bytes);
    p->buffers.push_back(b);
    return {(__bridge void*)b, b.contents, bytes};
  }
}
void Gpu::run(const char* k, const void* c, size_t bytes, const Buffer* bs, size_t count, int w, int h, int d) {
  @autoreleasepool {
    if (w <= 0 || h <= 0 || d <= 0) return;
    // A command buffer that runs for seconds blocks the screen, so long batches are split.
    if (p->enc && ++p->count >= 400) commit();
    if (!p->enc) { p->count = 0; p->cb = [p->queue commandBuffer]; p->enc = [p->cb computeCommandEncoder]; }   // serial: calls run in order
    auto it = p->pso.find(k);
    if (it == p->pso.end()) throw std::runtime_error(std::string("no kernel ") + k);
    [p->enc setComputePipelineState:it->second];
    if (bytes) [p->enc setBytes:c length:bytes atIndex:0];
    for (size_t i = 0; i < count; i++) [p->enc setBuffer:(__bridge id<MTLBuffer>)bs[i].id offset:0 atIndex:NSUInteger(i + 1)];
    NSUInteger tw = it->second.threadExecutionWidth;
    [p->enc dispatchThreads:MTLSizeMake(NSUInteger(w), NSUInteger(h), NSUInteger(d)) threadsPerThreadgroup:MTLSizeMake(tw, 1, 1)];
  }
}
void Gpu::commit() {
  if (!p->enc) return;
  [p->enc endEncoding]; [p->cb commit]; p->last = p->cb; p->enc = nil; p->cb = nil;
}
void Gpu::wait() {
  @autoreleasepool {
    commit();
    if (!p->last) return;
    [p->last waitUntilCompleted];
    if (p->last.status == MTLCommandBufferStatusError) throw std::runtime_error(std::string("GPU: ") + p->last.error.localizedDescription.UTF8String);
    p->gpu += p->last.GPUEndTime - p->last.GPUStartTime;
    p->last = nil;
  }
}
double Gpu::seconds() const { return p->gpu; }
