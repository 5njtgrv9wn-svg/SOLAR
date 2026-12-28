// CPU threads through Grand Central Dispatch. f(begin, end) must only write to its own range.
#pragma once
#ifdef __APPLE__
#include <dispatch/dispatch.h>
#endif
#include <algorithm>
#include <cstddef>

template <class F> void parallel_range(size_t n, F f, size_t grain = 1024) {
  if (n == 0) return;
#ifdef __APPLE__
  size_t chunks = (n + grain - 1) / grain;
  if (chunks > 96) chunks = 96;
  if (chunks <= 1) { f(size_t(0), n); return; }
  const F* pf = &f;
  dispatch_apply(chunks, dispatch_get_global_queue(QOS_CLASS_USER_INITIATED, 0), ^(size_t c) {
    size_t b = n * c / chunks, e = n * (c + 1) / chunks;
    if (b < e) (*pf)(b, e);
  });
#else
  (void)grain;
  f(0, n);
#endif
}
