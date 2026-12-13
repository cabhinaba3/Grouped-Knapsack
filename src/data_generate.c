#include "data_generate.h"

#include <limits.h>
#include <stdlib.h>
#include <string.h>

void gka_instance_free(struct gka_instance* inst) {
  free(inst->v);
  free(inst->w);
  free(inst->u);
  *inst = (struct gka_instance){0};
}

double gka_total_capacity_cost(const struct gka_instance* inst) {
  double total = 0.0;
  for (int i = 0; i < inst->n; ++i) total += inst->w[i] * inst->u[i];
  return total;
}

bool gka_parse_distribution(const char* str, enum gka_dist* out) {
  if (strcmp(str, "uniform") == 0) {
    *out = GKA_DIST_UNIFORM;
  } else if (strcmp(str, "normal") == 0) {
    *out = GKA_DIST_NORMAL;
  } else {
    return false;
  }
  return true;
}

const char* gka_distribution_name(enum gka_dist kind) {
  switch (kind) {
    case GKA_DIST_UNIFORM:
      return "uniform";
    case GKA_DIST_NORMAL:
      return "normal";
    case GKA_DIST_CUSTOM:
      return "custom";
  }
  return "unknown";
}

struct gka_generate_options gka_default_generate_options(void) {
  return (struct gka_generate_options){
      .v_spec = {.dist = GKA_DIST_UNIFORM, .lo = 1.0, .hi = 100.0, .mean = 50.5, .stddev = 16.5},
      .w_spec = {.dist = GKA_DIST_UNIFORM, .lo = 1.0, .hi = 100.0, .mean = 50.5, .stddev = 16.5},
      .u_spec = {.dist = GKA_DIST_UNIFORM, .lo = 0.0, .hi = 1.0, .mean = 0.5, .stddev = 1.0 / 6},
      .budget_ratio = 0.5,
      .seed = 0,
  };
}

static int validate_distribution(const char* name, const struct gka_field_spec* spec,
                                 struct gka_error* err) {
  if (spec->dist == GKA_DIST_NORMAL && spec->stddev <= 0.0)
    return gka_fail(err, "data_generate: %s's stddev must be positive", name);
  if (spec->dist == GKA_DIST_CUSTOM && !spec->sampler)
    return gka_fail(err, "data_generate: %s distribution is custom but no sampler was set", name);
  return 0;
}

static int validate_options(const struct gka_generate_options* opts, struct gka_error* err) {
  if (opts->v_spec.lo <= 0.0 || opts->v_spec.hi < opts->v_spec.lo)
    return gka_fail(err, "data_generate: need 0 < v's lo <= hi");
  if (opts->w_spec.lo <= 0.0 || opts->w_spec.hi < opts->w_spec.lo)
    return gka_fail(err, "data_generate: need 0 < w's lo <= hi");
  if (opts->u_spec.lo < 0.0 || opts->u_spec.hi > 1.0 || opts->u_spec.hi < opts->u_spec.lo)
    return gka_fail(err, "data_generate: need 0 <= u's lo <= hi <= 1");
  if (!(opts->budget_ratio > 0.0 && opts->budget_ratio < 1.0))  // rejects NaN too
    return gka_fail(err, "data_generate: need 0 < budget_ratio < 1");

  if (validate_distribution("v", &opts->v_spec, err) != 0) return -1;
  if (validate_distribution("w", &opts->w_spec, err) != 0) return -1;
  return validate_distribution("u", &opts->u_spec, err);
}

// Combines the batch seed with n so every item count in a sweep gets its own
// reproducible random stream instead of repeating the same one.
static uint64_t seed_for(uint64_t seed, int n) { return seed * 1000003ULL + (uint64_t)n + 1ULL; }

// Draws one value for a field. Normal is rejection-sampled (redraw any value
// outside [lo, hi]) rather than clamped, so the accepted values stay genuinely
// Normal-shaped within the bounds instead of piling up at an edge.
static int sample_field(const char* name, const struct gka_field_spec* spec, struct gka_mt64* rng,
                        double* out, struct gka_error* err) {
  switch (spec->dist) {
    case GKA_DIST_UNIFORM:
      *out = gka_uniform(rng, spec->lo, spec->hi);
      return 0;
    case GKA_DIST_NORMAL: {
      // Lives for this one draw: the spare deviate carries over between
      // rejected attempts and is discarded once a value is accepted.
      struct gka_normal dist = {.mean = spec->mean, .stddev = spec->stddev, .has_spare = false};
      enum { MAX_REJECTION_SAMPLES = 1000 };
      for (int attempt = 0; attempt < MAX_REJECTION_SAMPLES; ++attempt) {
        const double x = gka_normal_next(&dist, rng);
        if (x >= spec->lo && x <= spec->hi) {
          *out = x;
          return 0;
        }
      }
      return gka_fail(err,
                      "data_generate: %s's Normal(mean, stddev) rarely lands in [lo, hi]; "
                      "move mean/stddev closer to that range",
                      name);
    }
    case GKA_DIST_CUSTOM:
      *out = spec->sampler(rng, spec->sampler_data);
      return 0;
  }
  return gka_fail(err, "data_generate: unknown distribution kind");
}

int gka_generate_instance(int n, const struct gka_generate_options* opts, struct gka_instance* out,
                          struct gka_error* err) {
  *out = (struct gka_instance){0};
  if (n <= 0) return gka_fail(err, "data_generate: n must be positive");
  if (validate_options(opts, err) != 0) return -1;

  struct gka_mt64 rng;
  gka_mt64_seed(&rng, seed_for(opts->seed, n));

  struct gka_instance inst = {
      .n = n,
      .v = calloc((size_t)n, sizeof(double)),
      .w = calloc((size_t)n, sizeof(double)),
      .u = calloc((size_t)n, sizeof(double)),
  };
  if (!inst.v || !inst.w || !inst.u) {
    gka_out_of_memory(err);
    goto err_free;
  }

  double total_cost = 0.0;
  // u_i can legitimately be 0, so with tiny probability every draw is 0
  // (F^w_{[n]} = 0), which leaves no room for a positive budget C < F.
  // Retry the u draws a bounded number of times in that unlikely case.
  enum { MAX_ZERO_COST_RETRIES = 100 };
  for (int attempt = 0; attempt <= MAX_ZERO_COST_RETRIES; ++attempt) {
    total_cost = 0.0;
    for (int i = 0; i < n; ++i) {
      if (attempt == 0) {
        if (sample_field("v", &opts->v_spec, &rng, &inst.v[i], err) != 0) goto err_free;
        if (sample_field("w", &opts->w_spec, &rng, &inst.w[i], err) != 0) goto err_free;
      }
      if (sample_field("u", &opts->u_spec, &rng, &inst.u[i], err) != 0) goto err_free;
      total_cost += inst.w[i] * inst.u[i];
    }
    if (total_cost > 0.0) break;
    if (attempt == MAX_ZERO_COST_RETRIES) {
      gka_fail(err,
               "data_generate: could not draw a positive F^w_{[n]}; "
               "widen u's range/distribution");
      goto err_free;
    }
  }

  inst.budget = opts->budget_ratio * total_cost;
  *out = inst;
  return 0;

err_free:
  gka_instance_free(&inst);
  return -1;
}

int gka_generate_instances(const int* item_counts, int nr_counts,
                           const struct gka_generate_options* opts, struct gka_instance* out,
                           struct gka_error* err) {
  for (int i = 0; i < nr_counts; ++i) {
    if (gka_generate_instance(item_counts[i], opts, &out[i], err) != 0) {
      while (i > 0) gka_instance_free(&out[--i]);
      return -1;
    }
  }
  return 0;
}

int gka_parse_sweep_shape(const char* str, enum gka_sweep_shape* out, struct gka_error* err) {
  if (strcmp(str, "dense") == 0) {
    *out = GKA_SWEEP_DENSE;
  } else if (strcmp(str, "sparse") == 0) {
    *out = GKA_SWEEP_SPARSE;
  } else {
    return gka_fail(err, "--sweep: expected 'dense' or 'sparse', got '%s'", str);
  }
  return 0;
}

const char* gka_sweep_shape_name(enum gka_sweep_shape shape) {
  return shape == GKA_SWEEP_DENSE ? "dense" : "sparse";
}

int gka_item_counts(enum gka_sweep_shape shape, long long max_n, int** counts, int* nr_counts,
                    struct gka_error* err) {
  if (max_n <= 0) return gka_fail(err, "gka_item_counts: max_n must be positive");
  if (max_n > (long long)INT_MAX)
    return gka_fail(err, "gka_item_counts: max_n must fit in an int (<= 2147483647)");

  // Both shapes grow geometrically at the top end, so even max_n = INT_MAX
  // yields well under this many counts.
  enum { MAX_COUNTS = 256 };
  int* out = malloc(MAX_COUNTS * sizeof *out);
  if (!out) return gka_out_of_memory(err);
  int nr = 0;

  if (shape == GKA_SWEEP_DENSE) {
    for (long long i = 1; i <= max_n;) {
      out[nr++] = (int)i;
      if (i < 50) {
        i += 1;
      } else if (i < 1000) {
        i += 50;
      } else if (i < 10000) {
        i += 250;
      } else {
        i *= 2;
      }
    }
  } else {
    // 10, 20, 50, 100, 200, 500, ... : three points per decade.
    static const int mantissas[] = {1, 2, 5};
    for (long long decade = 10; decade <= max_n; decade *= 10) {
      for (int m = 0; m < 3; ++m) {
        const long long n = decade * mantissas[m];
        if (n > max_n) break;
        out[nr++] = (int)n;
      }
    }
  }

  // The step rules above overshoot max_n rather than landing on it, so a
  // sweep asked for "up to 100000" would otherwise stop at 80000.
  if (nr == 0 || out[nr - 1] != (int)max_n) out[nr++] = (int)max_n;

  *counts = out;
  *nr_counts = nr;
  return 0;
}

int gka_default_item_counts(int** counts, int* nr_counts, struct gka_error* err) {
  return gka_item_counts(GKA_SWEEP_DENSE, GKA_DEFAULT_MAX_N, counts, nr_counts, err);
}
