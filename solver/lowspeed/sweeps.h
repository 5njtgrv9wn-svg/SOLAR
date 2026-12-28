#pragma once

namespace solar {
// Pair each 3-D order with its reverse. Every direction is first, second
// and last twice, and each pair occurs in both orders equally often.
constexpr int sweep_period(int dimensions) { return dimensions==3 ? 6 : 2; }
constexpr int sweep_index(int dimensions,int step,int pass) {
  if (dimensions==2) return (step+pass)%2;
  return (step/2+(step%2 ? 2-pass : pass))%3;
}
}
