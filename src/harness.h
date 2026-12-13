#ifndef GKA_SRC_HARNESS_H_
#define GKA_SRC_HARNESS_H_

#include <stddef.h>
#include <stdint.h>

#include "data_generate.h"
#include "error.h"

// The experiment-side layer both binaries share: solve one instance with both
// methods, time those solves, build batches of instances in parallel, and
// aggregate repeated measurements.
//
// Nothing here changes what dantzig.c or grouped.c compute; it only decides
// what gets run, when it gets timed, and what runs concurrently.

// One instance solved both ways. Start from {0}; release with
// gka_solve_outcome_free. Solving into a used result replaces its contents.
struct gka_solve_outcome {
  double* z_dantzig;  // exact fractional optimum
  double* z_grouped;  // Algorithm 1's allocation
  double v_star;      // V*  = sum_i v_i * z_dantzig_i
  double v_grouped;   // V^gp = sum_i v_i * z_grouped_i
  int nr_groups;      // m, the number of groups actually formed
};

void gka_solve_outcome_free(struct gka_solve_outcome* res);

// (V* - V^gp) / V* as a percentage.
double gka_error_percent(const struct gka_solve_outcome* res);

// The grouping tolerance for one instance: when `rel_delta` is positive
// (must be in (0,1)), that fraction of this instance's trimmed ratio spread;
// otherwise (NAN or not positive) the value derived from the same spread
// that yields roughly nr_groups groups. Deriving either involves a sort, so
// callers do it once per instance rather than once per repetition.
int gka_resolve_delta(const struct gka_instance* inst, double rel_delta, int nr_groups,
                      double* delta, struct gka_error* err);

// Dantzig plus the full grouped pipeline (build the groups, then run Algorithm
// 1). Touches nothing shared, so it is safe to call concurrently with distinct
// outcomes.
int gka_solve_both(const struct gka_instance* inst, double delta, struct gka_solve_outcome* res,
                   struct gka_error* err);

// Keeps the CPU busy for a moment, so it is at full speed before the first
// timed solve. This program starts so quickly that the small instances would
// otherwise be timed on a core that is still ramping up.
void gka_warm_up_cpu(void);

// Wall-clock milliseconds for the same two solves, measured separately and
// leaving the solutions in `res`. Timing only means something on an
// otherwise idle core, so this must be called from a single thread while no
// other solve is running.
struct gka_timings {
  double dantzig_ms;
  double grouped_ms;
};
int gka_time_both(const struct gka_instance* inst, double delta, struct gka_solve_outcome* res,
                  struct gka_timings* timings, struct gka_error* err);

// A batch of instances to build up front, one per (n, seed) pair.
struct gka_instance_spec {
  int n;
  uint64_t seed;
};

struct gka_instance_batch {
  struct gka_instance* instances;
  double* deltas;  // deltas[i] goes with instances[i]
  size_t nr_instances;
};

void gka_instance_batch_free(struct gka_instance_batch* batch);

// Builds every spec's instance and grouping tolerance in parallel. This is the
// untimed setup work, so running it concurrently costs the measurements
// nothing. opts supplies the value/cost/limit ranges and budget ratio; each
// spec's own seed overrides opts->seed. rel_delta and nr_groups are
// forwarded to gka_resolve_delta as-is.
int gka_generate_batch(const struct gka_instance_spec* specs, size_t nr_specs,
                       const struct gka_generate_options* opts, double rel_delta, int nr_groups,
                       struct gka_instance_batch* out, struct gka_error* err);

// nr must be positive. gka_median reorders `values`.
double gka_median(double* values, size_t nr);
double gka_mean(const double* values, size_t nr);

#endif  // GKA_SRC_HARNESS_H_
