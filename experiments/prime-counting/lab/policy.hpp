#pragma once
#include <cstdint>
#include <stdexcept>

// Empirical policy for 4-thread count-only queries. The unsigned
// 128-bit comparison avoids rounding near the cut and 64-bit overflow.
inline bool use_sieve(int64_t x, int64_t width) {
  if(x < 1000000000000LL || x > 100000000000000LL || width<1 || width>x)
    throw std::invalid_argument("policy domain: 1e12 <= x <= 1e14, 1 <= width <= x");
  using wide=__uint128_t;
  return wide(width)*width <= wide(10000)*x;
}
