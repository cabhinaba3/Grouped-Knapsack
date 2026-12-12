#ifndef GKA_SRC_DATA_GENERATE_H_
#define GKA_SRC_DATA_GENERATE_H_

#include <stdbool.h>
#include <stdint.h>

#include "error.h"
#include "rng.h"

// Random instance generation for the bounded fractional knapsack problem
//
//   I = (v, w, u, C),  items indexed 0..n-1
//     v_i > 0   value
//     w_i > 0   cost
//     u_i in [0,1]  capacity limit
//     C >= 0    budget, with C < F^w_{[n]} := sum_i w_i * u_i
//
// so that the budget can never saturate every item at once.

struct gka_instance {
  int n;
  double* v;  // n entries each
  double* w;
  double* u;
  double budget;
};

// Releases the arrays and zeroes the struct. Safe on a zeroed instance.
void gka_instance_free(struct gka_instance* inst);

// F^w_{[n]} = sum_i w_i * u_i, the total cost if every item were filled to its
// capacity limit.
double gka_total_capacity_cost(const struct gka_instance* inst);

// How one field (v, w, or u) gets drawn.
enum gka_dist { GKA_DIST_UNIFORM, GKA_DIST_NORMAL, GKA_DIST_CUSTOM };

// Parses "uniform"/"normal" (case-sensitive) and returns false on anything
// else, including "custom": GKA_DIST_CUSTOM needs a sampler set directly in C
// and has no CLI spelling.
bool gka_parse_distribution(const char* str, enum gka_dist* out);
const char* gka_distribution_name(enum gka_dist kind);

// A caller-supplied draw. Instances are generated concurrently, so whatever
// `data` points to must be safe to use from several threads at once.
typedef double (*gka_sampler_fn_t)(struct gka_mt64* rng, void* data);

// One field's random draw.
//   uniform: samples uniformly in [lo, hi].
//   normal:  samples Normal(mean, stddev), re-drawing (bounded retries) any
//            value outside [lo, hi] so the field's hard constraints still hold
//            (v, w > 0; u in [0,1]) -- a rejection-sampled truncated normal
//            rather than a clamp, so the accepted distribution stays genuinely
//            Gaussian-shaped within the bounds.
//   custom:  calls `sampler(rng, sampler_data)`, an escape hatch for any
//            other distribution (lognormal, exponential, ...); only reachable
//            by filling in a struct gka_field_spec in C, not via the CLI.
struct gka_field_spec {
  enum gka_dist dist;
  double lo, hi;             // uniform's range; normal's rejection bounds
  double mean, stddev;       // normal only
  gka_sampler_fn_t sampler;  // custom only
  void* sampler_data;        // custom only
};

struct gka_generate_options {
  struct gka_field_spec v_spec;  // v_i
  struct gka_field_spec w_spec;  // w_i
  struct gka_field_spec u_spec;  // u_i, in [0,1]
  double budget_ratio;           // C = budget_ratio * F^w_{[n]}, must be in (0,1)
  uint64_t seed;
};

struct gka_generate_options gka_default_generate_options(void);

// Generates one random instance with n items. The same (n, opts->seed) pair
// always reproduces the same instance, so callers may generate instances
// concurrently without affecting each other's results. On success the caller
// owns *out and releases it with gka_instance_free.
int gka_generate_instance(int n, const struct gka_generate_options* opts, struct gka_instance* out,
                          struct gka_error* err);

// Generates one instance per entry of item_counts, typically an increasing
// sequence of n, e.g. {10, 100, 1000, ...}. out must have room for `nr_counts`.
int gka_generate_instances(const int* item_counts, int nr_counts,
                           const struct gka_generate_options* opts, struct gka_instance* out,
                           struct gka_error* err);

// Shape of the n-sweep the experiments run over.
//   dense  - fine near the small end (steps of 1, then 50, then 250) and
//            doubling past 10000; good for resolving the runtime curve.
//   sparse - a 1-2-5 sequence per decade; ~13 points to max_n, for quick runs.
enum gka_sweep_shape { GKA_SWEEP_DENSE, GKA_SWEEP_SPARSE };

// Parses "dense"/"sparse".
int gka_parse_sweep_shape(const char* str, enum gka_sweep_shape* out, struct gka_error* err);
const char* gka_sweep_shape_name(enum gka_sweep_shape shape);

// Item counts from 1 (dense) or 10 (sparse) up to and including max_n.
// max_n is taken as long long and rejected above INT_MAX: the counts are used
// as `int` n throughout, and a sweep that walks past 2^31 would both overflow
// that and ask for more memory than any machine has.
// On success the caller frees *counts.
int gka_item_counts(enum gka_sweep_shape shape, long long max_n, int** counts, int* nr_counts,
                    struct gka_error* err);

// The sweep used when no --sweep/--max-n is given: dense up to 100000, matching
// the sizes the README and the checked-in figures describe.
#define GKA_DEFAULT_MAX_N 100000LL
int gka_default_item_counts(int** counts, int* nr_counts, struct gka_error* err);

#endif  // GKA_SRC_DATA_GENERATE_H_
