#include "rng.h"

#include <math.h>

enum { MT_STATE_SIZE = 312, MT_SHIFT_SIZE = 156 };

void gka_mt64_seed(struct gka_mt64* rng, uint64_t seed) {
  rng->state[0] = seed;
  for (int i = 1; i < MT_STATE_SIZE; ++i) {
    const uint64_t prev = rng->state[i - 1];
    rng->state[i] = 6364136223846793005ULL * (prev ^ (prev >> 62)) + (uint64_t)i;
  }
  rng->pos = MT_STATE_SIZE;
}

static uint64_t twist(uint64_t upper, uint64_t lower, uint64_t shifted) {
  const uint64_t x = (upper & 0xFFFFFFFF80000000ULL) | (lower & 0x7FFFFFFFULL);
  return shifted ^ (x >> 1) ^ ((x & 1) ? 0xB5026F5AA96619E9ULL : 0);
}

uint64_t gka_mt64_next(struct gka_mt64* rng) {
  uint64_t* s = rng->state;
  if (rng->pos >= MT_STATE_SIZE) {
    int i = 0;
    for (; i < MT_STATE_SIZE - MT_SHIFT_SIZE; ++i)
      s[i] = twist(s[i], s[i + 1], s[i + MT_SHIFT_SIZE]);
    for (; i < MT_STATE_SIZE - 1; ++i)
      s[i] = twist(s[i], s[i + 1], s[i + MT_SHIFT_SIZE - MT_STATE_SIZE]);
    s[MT_STATE_SIZE - 1] = twist(s[MT_STATE_SIZE - 1], s[0], s[MT_SHIFT_SIZE - 1]);
    rng->pos = 0;
  }

  uint64_t x = s[rng->pos++];
  x ^= (x >> 29) & 0x5555555555555555ULL;
  x ^= (x << 17) & 0x71D67FFFEDA60000ULL;
  x ^= (x << 37) & 0xFFF7EEE000000000ULL;
  x ^= x >> 43;
  return x;
}

// One engine output scaled by 2^-64, i.e. generate_canonical<double, 53>.
static double canonical(struct gka_mt64* rng) {
  return (double)gka_mt64_next(rng) / 18446744073709551616.0;
}

double gka_uniform(struct gka_mt64* rng, double lo, double hi) {
  return (hi - lo) * canonical(rng) + lo;
}

double gka_normal_next(struct gka_normal* dist, struct gka_mt64* rng) {
  double ret;
  if (dist->has_spare) {
    dist->has_spare = false;
    ret = dist->spare;
  } else {
    double u, v, s;
    do {
      u = gka_uniform(rng, -1.0, 1.0);
      v = gka_uniform(rng, -1.0, 1.0);
      s = u * u + v * v;
    } while (s > 1.0 || s == 0.0);
    const double scale = sqrt(-2.0 * log(s) / s);
    dist->spare = v * scale;
    dist->has_spare = true;
    ret = u * scale;
  }
  return ret * dist->stddev + dist->mean;
}
