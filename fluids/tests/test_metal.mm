// Exercise both lookup functions in the same offset buffer layout used by a solver.
#import <Metal/Metal.h>
#include "../fluid.hpp"

int main(int argc, char** argv) {
  @autoreleasepool {
    if (argc < 3) return 2;
    std::string src = read_text(argv[1]);
    src += R"(
kernel void look(constant FluidTableHead* h [[buffer(0)]], device const float* t [[buffer(1)]],
                 device const float2* q [[buffer(2)]], device float2* r [[buffer(3)]],
                 uint i [[thread_position_in_grid]]) {
  r[i] = float2(fluid_table_mu(h[0], t, q[i].x, q[i].y), fluid_table_rho(h[1], t, q[i].x));
}
)";
    size_t pos = src.find("#pragma once");
    if (pos != std::string::npos) src.replace(pos, 12, "");
    id<MTLDevice> dev = MTLCreateSystemDefaultDevice();
    NSError* err = nil;
    if (!dev) { printf("no GPU, test skipped\n"); return 0; }
    auto lib = [dev newLibraryWithSource:@(src.c_str()) options:nil error:&err];
    if (!lib) { fprintf(stderr, "%s\n", err.localizedDescription.UTF8String); return 1; }
    auto pipe = [dev newComputePipelineStateWithFunction:[lib newFunctionWithName:@"look"] error:&err];
    if (!pipe) { fprintf(stderr, "%s\n", err.localizedDescription.UTF8String); return 1; }
    auto queue = [dev newCommandQueue];
    if (!queue) return 1;
    double max_table = 0, max_formula = 0;
    constexpr int N = 4096;
    for (int a = 2; a < argc; a++) {
      auto f = solar::load(argv[a]);
      const auto& m = f.get("viscosity");
      const auto& d = f.get("density");
      auto mu = solar::make_mu_table(f, m.T_lo, m.T_hi);
      auto rho = solar::make_rho_table(f, d.T_lo, d.T_hi);
      static_assert(sizeof(FluidTableHead) == 32);
      FluidTableHead h[] = {mu.head, rho.head};
      std::vector<float> t = mu.values;
      h[1].offset = int(t.size());
      t.insert(t.end(), rho.values.begin(), rho.values.end());
      std::vector<float> q;
      for (int i = 0; i < N; i++) {
        const auto& range = i % 2 ? m : d;
        q.push_back(float(range.T_lo - 5 + (range.T_hi - range.T_lo + 10) * (i % 131) / 130));
        q.push_back(i < 64 ? 0.f : float(1e-4 * std::pow(1e10, (i / 64) / 63.0)));
      }
      auto tb = [dev newBufferWithBytes:t.data() length:4 * t.size() options:0];
      auto qb = [dev newBufferWithBytes:q.data() length:8 * N options:0];
      auto rb = [dev newBufferWithLength:8 * N options:0];
      if (!tb || !qb || !rb) return 1;
      auto cb = [queue commandBuffer];
      auto e = [cb computeCommandEncoder];
      [e setComputePipelineState:pipe]; [e setBytes:h length:sizeof h atIndex:0];
      [e setBuffer:tb offset:0 atIndex:1]; [e setBuffer:qb offset:0 atIndex:2]; [e setBuffer:rb offset:0 atIndex:3];
      [e dispatchThreads:MTLSizeMake(N, 1, 1) threadsPerThreadgroup:MTLSizeMake(64, 1, 1)];
      [e endEncoding]; [cb commit]; [cb waitUntilCompleted];
      if (!cb || cb.error) { fprintf(stderr, "Metal dispatch failed for %s\n", argv[a]); return 1; }
      auto r = static_cast<const float*>(rb.contents);
      for (int i = 0; i < N; i++) {
        float T = q[2*i], g = q[2*i+1];
        double cpu[] = {fluid_table_mu(h[0], t.data(), T, g), fluid_table_rho(h[1], t.data(), T)};
        double ref[] = {m.eval(T, 101325, std::clamp(double(g), 1e-3, 1e5)), d.eval(T)};
        for (int j : {0, 1}) {
          const double gpu = r[2*i+j];
          double dt = std::abs(gpu / cpu[j] - 1), df = std::abs(gpu / ref[j] - 1);
          if (!(dt <= 2e-5 && df <= 1e-3)) {
            fprintf(stderr, "%s %s T=%g g=%g GPU/table=%.4g GPU/formula=%.4g\n",
                    argv[a], j ? "rho" : "mu", T, g, dt, df);
            return 1;
          }
          max_table = std::max(max_table, dt);
          max_formula = std::max(max_formula, df);
        }
      }
    }
    printf("%s, %d Metal density and viscosity lookups, max relative error vs CPU table %.5g, vs double %.5g\n",
           dev.name.UTF8String, 2*N*(argc-2), max_table, max_formula);
    return 0;
  }
}
