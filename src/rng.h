#ifndef GKA_SRC_RNG_H_
#define GKA_SRC_RNG_H_

#include <stdbool.h>
#include <stdint.h>

// The random number generation the experiments are defined by: the 64-bit
// Mersenne Twister, and the uniform and normal transforms exactly as LLVM's
// libc++ computes them, so a seed gives the same instances as the earlier C++
// implementation built with Clang on macOS. (GNU libstdc++ orders its normal
// deviates differently, so normal draws do not match builds made with it.)

struct gka_mt64 {
  uint64_t state[312];
  int pos;
};

void gka_mt64_seed(struct gka_mt64* rng, uint64_t seed);
uint64_t gka_mt64_next(struct gka_mt64* rng);

// Uniform draw between lo and hi.
double gka_uniform(struct gka_mt64* rng, double lo, double hi);

// Marsaglia's polar method makes two normal deviates per round; the second is
// held in `spare` for the next call. Initialise with has_spare = false.
struct gka_normal {
  double mean;
  double stddev;
  double spare;
  bool has_spare;
};

double gka_normal_next(struct gka_normal* dist, struct gka_mt64* rng);

#endif  // GKA_SRC_RNG_H_
