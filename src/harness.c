#include "harness.h"

#include <assert.h>
#include <stdlib.h>
#include <time.h>

#include "dantzig.h"
#include "grouped.h"
#include "parallel.h"

// A monotonic clock with nanosecond resolution. macOS's CLOCK_MONOTONIC only
// ticks in microseconds, far too coarse for the small instances.
#if defined(__APPLE__)
#define GKA_CLOCK CLOCK_MONOTONIC_RAW
#else
#define GKA_CLOCK CLOCK_MONOTONIC
#endif

static struct timespec clock_now(void) {
  struct timespec now;
  clock_gettime(GKA_CLOCK, &now);
  return now;
}

static double elapsed_ms(struct timespec a, struct timespec b) {
  return (double)(b.tv_sec - a.tv_sec) * 1e3 + (double)(b.tv_nsec - a.tv_nsec) / 1e6;
}

#define WARM_UP_MS 200.0

void gka_warm_up_cpu(void) {
  const struct timespec start = clock_now();
  volatile double sink = 0.0;
  do {
    for (int i = 0; i < 100000; ++i) sink = sink + i;
  } while (elapsed_ms(start, clock_now()) < WARM_UP_MS);
}

void gka_solve_outcome_free(struct gka_solve_outcome* res) {
  free(res->z_dantzig);
  free(res->z_grouped);
  *res = (struct gka_solve_outcome){0};
}

double gka_error_percent(const struct gka_solve_outcome* res) {
  return (res->v_star - res->v_grouped) / res->v_star * 100.0;
}

int gka_resolve_delta(const struct gka_instance* inst, double rel_delta, int nr_groups,
                      double* delta, struct gka_error* err) {
  if (rel_delta > 0.0)
    return gka_delta_from_relative_tolerance(inst->v, inst->w, inst->n, rel_delta, delta, err);
  return gka_delta_for_group_count(inst->v, inst->w, inst->n, nr_groups, delta, err);
}

// Moves the two solutions into `res` and scores them.
static void record_outcome(const struct gka_instance* inst, double* z_dantzig, double* z_grouped,
                           int nr_groups, struct gka_solve_outcome* res) {
  gka_solve_outcome_free(res);
  res->z_dantzig = z_dantzig;
  res->z_grouped = z_grouped;
  res->nr_groups = nr_groups;
  res->v_star = gka_value(inst->v, z_dantzig, inst->n);
  res->v_grouped = gka_value(inst->v, z_grouped, inst->n);
}

int gka_time_both(const struct gka_instance* inst, double delta, struct gka_solve_outcome* res,
                  struct gka_timings* timings, struct gka_error* err) {
  const struct timespec dantzig_start = clock_now();
  double* z_dantzig = gka_dantzig_instance(inst);
  const struct timespec dantzig_end = clock_now();
  if (!z_dantzig) return gka_out_of_memory(err);

  // Full grouped pipeline, timed together: build the groups (sort by ratio +
  // bin), then run Algorithm 1 (sort groups, prefix sums, water-fill the
  // boundary group) -- the one-shot cost of solving this instance from
  // scratch, the same basis on which Dantzig above is timed.
  struct gka_groups groups;
  struct gka_grouped_result grouped = {0};
  const struct timespec grouped_start = clock_now();
  int ret = gka_group_by_ratio_bins(inst->v, inst->w, inst->n, delta, &groups, err);
  if (ret == 0)
    ret = gka_grouped_allocation(inst->w, inst->u, inst->n, groups.groups, groups.nr_groups,
                                 inst->budget, &grouped, err);
  const struct timespec grouped_end = clock_now();

  if (ret == 0) {
    record_outcome(inst, z_dantzig, grouped.z, groups.nr_groups, res);
    timings->dantzig_ms = elapsed_ms(dantzig_start, dantzig_end);
    timings->grouped_ms = elapsed_ms(grouped_start, grouped_end);
  } else {
    free(z_dantzig);
  }
  gka_groups_free(&groups);
  return ret;
}

int gka_solve_both(const struct gka_instance* inst, double delta, struct gka_solve_outcome* res,
                   struct gka_error* err) {
  struct gka_timings unused;
  return gka_time_both(inst, delta, res, &unused, err);
}

void gka_instance_batch_free(struct gka_instance_batch* batch) {
  if (batch->instances) {
    for (size_t i = 0; i < batch->nr_instances; ++i) gka_instance_free(&batch->instances[i]);
  }
  free(batch->instances);
  free(batch->deltas);
  *batch = (struct gka_instance_batch){0};
}

struct batch_ctx {
  const struct gka_instance_spec* specs;
  const struct gka_generate_options* opts;
  double rel_delta;
  int nr_groups;
  struct gka_instance_batch* batch;
};

static int build_one(size_t i, void* data, struct gka_error* err) {
  const struct batch_ctx* ctx = data;
  struct gka_generate_options opts = *ctx->opts;
  opts.seed = ctx->specs[i].seed;
  struct gka_instance* inst = &ctx->batch->instances[i];
  if (gka_generate_instance(ctx->specs[i].n, &opts, inst, err) != 0) return -1;
  return gka_resolve_delta(inst, ctx->rel_delta, ctx->nr_groups, &ctx->batch->deltas[i], err);
}

int gka_generate_batch(const struct gka_instance_spec* specs, size_t nr_specs,
                       const struct gka_generate_options* opts, double rel_delta, int nr_groups,
                       struct gka_instance_batch* out, struct gka_error* err) {
  *out = (struct gka_instance_batch){
      .instances = calloc(nr_specs ? nr_specs : 1, sizeof(struct gka_instance)),
      .deltas = calloc(nr_specs ? nr_specs : 1, sizeof(double)),
      .nr_instances = nr_specs,
  };
  if (!out->instances || !out->deltas) {
    gka_instance_batch_free(out);
    return gka_out_of_memory(err);
  }

  struct batch_ctx data = {specs, opts, rel_delta, nr_groups, out};
  if (gka_parallel_for(nr_specs, build_one, &data, err) != 0) {
    gka_instance_batch_free(out);
    return -1;
  }
  return 0;
}

static int cmp_double(const void* a, const void* b) {
  const double x = *(const double*)a;
  const double y = *(const double*)b;
  return (x > y) - (x < y);
}

double gka_median(double* values, size_t nr) {
  assert(nr > 0);
  qsort(values, nr, sizeof *values, cmp_double);
  const size_t mid = nr / 2;
  return nr % 2 != 0 ? values[mid] : 0.5 * (values[mid - 1] + values[mid]);
}

double gka_mean(const double* values, size_t nr) {
  assert(nr > 0);
  double total = 0.0;
  for (size_t i = 0; i < nr; ++i) total += values[i];
  return total / (double)nr;
}
